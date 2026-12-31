# ResidualPhyloDAE -- internal nn_module, not exported.
#
# NAME CLARIFICATION. "Residual" in the class name refers to the
# ResNet-style residual skip connections used INSIDE each GNN layer
# (h_next = norm(h + alpha * msg)). It does NOT mean that the module
# predicts a statistical residual (y - baseline). The output `delta`
# is a full per-cell prediction; it is blended with the baseline
# externally via `(1 - rs) * baseline + rs * delta`, and the loss
# (MSE / BCE / cross-entropy, dispatched by trait type in
# compute_mixed_loss) is computed on the BLEND, not on (y - baseline).
# The shrinkage penalty lambda_shrink * MSE(delta - baseline) is a
# regularisation choice that keeps `delta` close to the baseline when
# the GNN provides no useful correction -- it is not a statistical
# residual model.
#
# Architecture:
#   Input  : x (n_obs x p), coords (n_species x k), covs (n_obs x cov_dim)
#   Encoder: two linear layers with ReLU + dropout
#   Message: n_gnn_layers steps of graph message passing, each with
#            layer norm, ReLU, dropout, and per-layer learnable alpha
#            (ResNet-style skip: h_next = norm(h + alpha * msg)).
#            Two modes: simple adjacency multiplication (default) or
#            attention-based message passing (use_attention = TRUE).
#            Attention uses scaled dot-product with a learnable
#            log-adjacency bias so the model is initialised close to
#            the phylogenetic prior but can learn to deviate.
#            When multi_obs=TRUE, observations are aggregated to species
#            before message passing, then broadcast back.
#   Decoder: two linear layers -> delta (n_obs x p)
#   Output : (1-rs) * baseline + rs * delta,  rs = sigmoid(res_raw) * cap
#
# res_raw is a per-column vector (length p), so each latent column has
# its own learnable blend gate.  Continuous columns init at ~0.135
# effective gate; discrete columns init near 0.  Safety comes from
# lambda_gate regularisation, not the architectural cap.

# torch binds `self` when it constructs the module.
utils::globalVariables("self")

ResidualPhyloDAE_module <- local({
  module <- NULL
  function() {
    if (is.null(module)) module <<- torch::nn_module(
  "ResidualPhyloDAE",
  initialize = function(input_dim = NULL, hidden_dim = NULL, coord_dim = NULL,
                        cov_dim,
                        per_column_rs = TRUE, n_gnn_layers = 2L,
                        gate_cap = 0.8, use_attention = FALSE,
                        n_user_cov = 0L, dropout = 0.10,
                        # New Phase-9 aliases and parameters
                        p_latent = NULL,   # alias for input_dim
                        hidden   = NULL,   # alias for hidden_dim
                        k_eigen  = NULL,   # alias for coord_dim
                        use_transformer_blocks = TRUE,
                        n_heads  = 4L,
                        ffn_mult = 4L,
                        # Within-row cross-trait attention (B3, 2026-05-18)
                        use_trait_attention = FALSE,
                        n_trait_heads       = 2L,
                        trait_embed_dim     = 32L) {
    # Resolve aliases: new names take precedence over legacy names
    if (!is.null(p_latent)) input_dim  <- p_latent
    if (!is.null(hidden))   hidden_dim <- hidden
    if (!is.null(k_eigen))  coord_dim  <- k_eigen
    stopifnot(!is.null(input_dim), !is.null(hidden_dim), !is.null(coord_dim))

    # Within-row cross-trait attention adds a pooled trait-embedding to the
    # encoder input. Each trait value gets a learnable positional embedding,
    # self-attention mixes them across the row, mean-pool produces a
    # trait_embed_dim feature that is concat'd alongside (x, coords, covs).
    self$use_trait_attention <- isTRUE(use_trait_attention)
    self$n_trait_heads       <- as.integer(n_trait_heads)
    self$trait_embed_dim     <- as.integer(trait_embed_dim)

    total_input <- input_dim + coord_dim + cov_dim
    if (self$use_trait_attention) {
      total_input <- total_input + self$trait_embed_dim
    }
    self$n_user_cov <- as.integer(n_user_cov)

    # Store Phase-9 hyperparameters as fields (for model_config and tests)
    self$use_transformer_blocks <- isTRUE(use_transformer_blocks)
    self$n_heads  <- as.integer(n_heads)
    self$ffn_mult <- as.integer(ffn_mult)

    # ---- Trait-attention sub-module (B3) ------------------------------------
    # value_proj:    scalar trait value -> trait_embed_dim
    # trait_pos:    learnable positional embedding per trait column
    # trait_attn:    one multihead attention block over the trait sequence
    if (self$use_trait_attention) {
      self$trait_value_proj <- torch::nn_linear(1L, self$trait_embed_dim)
      self$trait_pos_embed  <- torch::nn_parameter(
        torch::torch_randn(c(1L, input_dim, self$trait_embed_dim)) * 0.02
      )
      self$trait_attn <- torch::nn_multihead_attention(
        embed_dim   = self$trait_embed_dim,
        num_heads   = self$n_trait_heads,
        dropout     = dropout,
        batch_first = TRUE
      )
      self$trait_attn_norm <- torch::nn_layer_norm(self$trait_embed_dim)
    }

    self$enc1 <- torch::nn_linear(total_input, hidden_dim)
    self$enc2 <- torch::nn_linear(hidden_dim,  hidden_dim)

    # Multi-layer graph message passing
    self$n_gnn_layers <- as.integer(n_gnn_layers)

    if (self$use_transformer_blocks) {
      # ---- Phase-9 path: GraphTransformerBlock stack -------------------------
      # n_gnn_layers instances of multi-head attention + FFN + pre-norm.
      # The log-adj bias preserves the phylogenetic prior; near-zero FFN init
      # keeps the stack close to identity at init (gate-closed safety).
      #
      # Fix H (2026-04-25): when user covariates are present (n_user_cov > 0),
      # each transformer block also gets a per-layer cov-injection MLP.
      # forward() then passes the cov_encoder output to every block, so the
      # phylogenetic message passing has covariate-derived features
      # available at every layer rather than only at the input encoder.
      cov_inject_blocks <- (n_user_cov > 0L)
      self$transformer_blocks <- torch::nn_module_list(lapply(
        seq_len(n_gnn_layers), function(i) {
          GraphTransformerBlock(
            hidden_dim = as.integer(hidden_dim),
            n_heads    = as.integer(n_heads),
            ffn_mult   = as.integer(ffn_mult),
            dropout    = dropout,
            cov_inject = cov_inject_blocks
          )
        }
      ))
    } else {
      # ---- Legacy path: single-head attention or simple adjacency -------------
      # Each layer has its own linear transform, layer norm, and learnable
      # alpha gate (ResNet-style skip: h_next = norm(h + alpha * msg)).
      self$msg_layers  <- torch::nn_module_list(lapply(
        seq_len(n_gnn_layers), function(i) torch::nn_linear(hidden_dim, hidden_dim)
      ))
      self$layer_norms <- torch::nn_module_list(lapply(
        seq_len(n_gnn_layers), function(i) torch::nn_layer_norm(hidden_dim)
      ))
      # Per-layer learnable alpha gates (init 0.05)
      self$alphas <- torch::nn_module_list(lapply(
        seq_len(n_gnn_layers), function(i) {
          m <- torch::nn_module("AlphaHolder",
            initialize = function() {
              self$val <- torch::nn_parameter(torch::torch_tensor(0.05))
            }
          )
          m()
        }
      ))

      # Attention-based message passing (optional within legacy path) -----------
      self$use_attention <- use_attention
      if (use_attention) {
        attn_dim <- as.integer(max(hidden_dim %/% 4L, 16L))
        self$attn_dim <- attn_dim
        self$query_layers <- torch::nn_module_list(lapply(
          seq_len(n_gnn_layers), function(i) torch::nn_linear(hidden_dim, attn_dim)
        ))
        self$key_layers <- torch::nn_module_list(lapply(
          seq_len(n_gnn_layers), function(i) torch::nn_linear(hidden_dim, attn_dim)
        ))
        self$value_layers <- torch::nn_module_list(lapply(
          seq_len(n_gnn_layers), function(i) torch::nn_linear(hidden_dim, hidden_dim)
        ))
        # Learnable scale for adjacency bias (initialised to 1.0)
        self$attn_bias_scale <- torch::nn_module_list(lapply(
          seq_len(n_gnn_layers), function(i) {
            m <- torch::nn_module("BiasScale",
              initialize = function() {
                self$val <- torch::nn_parameter(torch::torch_tensor(1.0))
              }
            )
            m()
          }
        ))
        self$attn_drop <- seeded_dropout(dropout)
      }
    } # end legacy path

    # Covariate sub-network (Fix B, 2026-04-25).  Two-stage architecture:
    #   1. cov_encoder: dedicated MLP that maps raw covariates to a
    #      hidden_dim-sized latent representation.  Gives the covariates
    #      their own nonlinear capacity, independent of the phylogenetic
    #      graph layers.
    #   2. obs_refine: takes (h_after_GNN, cov_h) and produces a
    #      hidden_dim-sized refinement that is added back into h via a
    #      residual connection.
    #
    # Why two stages: the previous design fed raw covariates (5 dims, say)
    # concatenated to h (hidden_dim, e.g. 32) into the obs_refine MLP.
    # The first linear layer compressed (hidden_dim + n_user_cov) -> hidden_dim,
    # which drowned the 5 covariate dimensions in the projection of the
    # 32-dim phylogenetic hidden state.  cov_encoder ensures the covariates
    # get their own hidden_dim of capacity before being mixed in.
    #
    # Fires whenever n_user_cov > 0 (single-obs and multi-obs both).  In
    # multi-obs mode this also restores within-species covariate variation
    # lost during species-level pooling (e.g. CTmax at different
    # acclimation temperatures).
    if (n_user_cov > 0L) {
      # Nonlinear cov path: dedicated MLP encoder + obs_refine residual.
      self$cov_encoder <- torch::nn_sequential(
        torch::nn_linear(as.integer(n_user_cov), hidden_dim),
        torch::nn_relu(),
        seeded_dropout(dropout),
        torch::nn_linear(hidden_dim, hidden_dim),
        torch::nn_relu()
      )
      self$obs_refine <- torch::nn_sequential(
        torch::nn_linear(hidden_dim + hidden_dim, hidden_dim),
        torch::nn_relu(),
        torch::nn_linear(hidden_dim, hidden_dim)
      )

      # Linear cov path (Fix C, 2026-04-25): a direct linear projection
      # from raw covariates to the input_dim output space, added to delta.
      # This gives the model an unobstructed linear-regression path on
      # covariates, equivalent to the fixed-effect part of phylolm.
      # Without it, the GNN's blended-MSE training had to learn linear
      # cov effects via gradient descent through several layers of
      # nonlinearity, which empirically converges to a much worse
      # solution than direct regression (smoke tests showed pigauto
      # 1.85x RMSE vs phylolm-lambda BLUP on linear-effect cells).
      self$cov_linear <- torch::nn_linear(as.integer(n_user_cov), input_dim,
                                            bias = TRUE)
      # Initialise close to zero so the linear path doesn't dominate at
      # start.  Training will pull it to fitted regression coefficients.
      torch::with_no_grad({
        self$cov_linear$weight$mul_(0.01)
        self$cov_linear$bias$zero_()
      })
    }

    self$dec1 <- torch::nn_linear(hidden_dim,  hidden_dim)
    self$dec2 <- torch::nn_linear(hidden_dim,  input_dim)   # outputs delta

    # Learnable blend gate: sigmoid(res_raw) * gate_cap. Historically
    # named "residual scale" because it weights the GNN branch of the
    # blend; it is NOT a statistical residual coefficient.
    # Per-column vector allows each latent column to have its own gate.
    self$per_column_rs <- per_column_rs
    self$gate_cap      <- gate_cap
    if (per_column_rs) {
      self$res_raw <- torch::nn_parameter(
        torch::torch_full(input_dim, -1.0, dtype = torch::torch_float())
      )
    } else {
      self$res_raw <- torch::nn_parameter(torch::torch_tensor(-1.0))
    }

    self$act  <- torch::nn_relu()
    self$drop <- seeded_dropout(dropout)

    # Learned mask token replaces corrupted trait values in the input
    self$mask_token <- torch::nn_parameter(torch::torch_zeros(c(1L, input_dim)))
  },

  forward = function(x, coords, covs, adj, obs_to_species = NULL,
                     baseline_mu = NULL, D_sq = NULL, visible = NULL) {
    # x:     (n_obs x p)      -- input traits (possibly with mask tokens)
    # coords: (n_species x k) -- spectral coordinates (species-level)
    # covs:  (n_obs x cov_dim) -- covariates (baseline + mask indicator)
    # adj:   (n_species x n_species) -- phylogenetic adjacency
    # obs_to_species: long tensor (n_obs,) -- maps obs to species index.
    #   NULL when single-obs (n_obs = n_species).
    # baseline_mu: (n_obs x p) optional. When provided, returns the blended
    #   prediction (1-rs)*baseline_mu + rs*delta directly (a single tensor).
    #   When NULL (legacy API), returns list(delta = ..., rs = ...).
    # D_sq: (n_species x n_species) or NULL. Squared cophenetic distances for
    #   the per-head Gaussian bandwidth in GraphTransformerBlock (B2). When
    #   NULL, each block falls back to the log(adj) prior path.
    # visible: ignored here; used by ColumnGraphNet (same call signature).

    multi_obs <- !is.null(obs_to_species)

    if (multi_obs) {
      # Expand species-level coords to observation level
      coords_obs <- coords$index_select(1L, obs_to_species)
    } else {
      coords_obs <- coords
    }

    # ---- B3: within-row cross-trait attention -------------------------------
    # Build per-trait tokens from x, self-attend within each row, mean-pool to
    # a single trait_embed_dim feature that the encoder sees alongside x.
    if (isTRUE(self$use_trait_attention)) {
      # x: (n_obs, p_latent) -> (n_obs, p_latent, 1) -> (n_obs, p_latent, E)
      tokens <- self$trait_value_proj(x$unsqueeze(-1L))
      tokens <- tokens + self$trait_pos_embed
      attn_out <- seeded_self_attention(self$trait_attn, tokens)
      attn_out <- self$trait_attn_norm(tokens + attn_out)  # pre-norm-style residual
      trait_pooled <- attn_out$mean(dim = 2L)              # (n_obs, E)
      combined <- torch::torch_cat(
        list(x, coords_obs, covs, trait_pooled), dim = 2L
      )
    } else {
      combined <- torch::torch_cat(list(x, coords_obs, covs), dim = 2L)
    }

    h <- self$enc1(combined)
    h <- self$act(h)
    h <- self$drop(h)
    h <- self$enc2(h)
    h <- self$act(h)

    # ---- Message passing (species level) ------------------------------------
    if (multi_obs) {
      # Aggregate observations to species: scatter_mean
      n_species <- as.integer((D_sq %||% adj)$size(1))
      h_species <- scatter_mean(h, obs_to_species, n_species)
    } else {
      h_species <- h
    }

    # Fix H prep: compute species-level cov_h ONCE per forward, pass to
    # each transformer block.  Only when transformer_blocks were
    # constructed with cov_inject=TRUE (i.e. n_user_cov > 0 at init).
    cov_h_sp <- NULL
    if (self$n_user_cov > 0L && !is.null(self$cov_encoder)) {
      total_cov <- as.integer(covs$size(2))
      user_covs <- covs$narrow(2L, total_cov - self$n_user_cov + 1L,
                               self$n_user_cov)
      cov_h <- self$cov_encoder(user_covs)
      cov_h_sp <- if (multi_obs) {
        scatter_mean(cov_h, obs_to_species, as.integer((D_sq %||% adj)$size(1)))
      } else {
        cov_h
      }
    }

    if (self$use_transformer_blocks) {
      # ---- Phase-9 path: iterate through GraphTransformerBlock stack ---------
      # Each block takes (h_species, adj, D_sq, cov_h) and returns updated
      # h_species.  The blocks handle multi-head attention + FFN + pre-norm
      # + residual internally.  When D_sq is provided (B2), per-head
      # Gaussian bandwidth fires.  When cov_h_sp is provided AND the block
      # was built with cov_inject=TRUE (Fix H), the block also adds a
      # learned cov-projection at this layer.
      for (l in seq_len(self$n_gnn_layers)) {
        h_species <- self$transformer_blocks[[l]](h_species, adj,
                                                  D_sq = D_sq,
                                                  cov_h = cov_h_sp)
      }
    } else {
      # ---- Legacy path: single-head attention or simple adjacency ------------

      # Precompute log-adjacency for attention bias (only when using attention)
      if (self$use_attention) {
        log_adj <- torch::torch_log(adj$clamp(min = 1e-8))
      }

      for (l in seq_len(self$n_gnn_layers)) {
        if (self$use_attention) {
          # Attention-based message passing with phylogenetic prior
          Q <- self$query_layers[[l]](h_species)
          K <- self$key_layers[[l]](h_species)
          V <- self$value_layers[[l]](h_species)

          # Scaled dot-product attention + adjacency bias
          attn_scores <- torch::torch_matmul(Q, K$t()) / sqrt(self$attn_dim)
          attn_scores <- attn_scores + self$attn_bias_scale[[l]]$val * log_adj

          attn_weights <- torch::nnf_softmax(attn_scores, dim = 2L)
          attn_weights <- self$attn_drop(attn_weights)

          m <- torch::torch_matmul(attn_weights, V)
        } else {
          m <- torch::torch_matmul(adj, h_species)
          m <- self$msg_layers[[l]](m)
        }
        m <- self$layer_norms[[l]](m)
        m <- self$act(m)
        m <- self$drop(m)
        h_species <- h_species + self$alphas[[l]]$val * m
      }
    } # end message-passing dispatch

    if (multi_obs) {
      # Expand back from species to observation level
      h <- h_species$index_select(1L, obs_to_species)
    } else {
      h <- h_species
    }

    # Covariate refinement (Fix B): two-stage covariate sub-network.
    # cov_encoder gives raw covs their own hidden_dim of nonlinear capacity;
    # obs_refine then mixes that with the GNN-output h via residual.
    #
    # Fires in BOTH single-obs and multi-obs modes whenever n_user_cov > 0.
    # In multi-obs mode this also restores within-species covariate
    # variation lost during species-level pooling.
    if (self$n_user_cov > 0L && !is.null(self$obs_refine)) {
      # cov_h is the obs-level cov-encoder output (computed earlier and
      # also passed into the GNN blocks via cov_h_sp).  We reuse it here
      # to avoid running cov_encoder twice per forward pass.  cov_h
      # exists since n_user_cov > 0 implies cov_encoder was created.
      h <- h + self$obs_refine(torch::torch_cat(list(h, cov_h), dim = 2L))
    }

    h     <- self$dec1(h)
    h     <- self$act(h)
    delta <- self$dec2(h)

    # Linear cov path (Fix D, 2026-04-25): the direct linear projection
    # is added to BOTH the baseline and the delta path, so it contributes
    # to pred regardless of the blend gate r.  This mirrors phylolm's
    # fixed-effects decomposition: pred = X*beta + (BM or GNN nonlinear
    # corrections).  Without this, the linear cov contribution was
    # multiplied by r in the blend, vanishing whenever the gate stayed
    # closed.
    fixed_effects <- NULL
    if (self$n_user_cov > 0L && !is.null(self$cov_linear)) {
      total_cov <- as.integer(covs$size(2))
      user_covs <- covs$narrow(2L, total_cov - self$n_user_cov + 1L,
                               self$n_user_cov)
      fixed_effects <- self$cov_linear(user_covs)
    }

    # Bounded blend gate in (0, gate_cap)
    if (self$per_column_rs) {
      rs <- torch::torch_sigmoid(self$res_raw)$unsqueeze(1L) * self$gate_cap
    } else {
      rs <- torch::torch_sigmoid(self$res_raw) * self$gate_cap
    }

    # Return: blended prediction when baseline_mu provided; otherwise legacy list
    if (!is.null(baseline_mu)) {
      blended <- (1 - rs) * baseline_mu + rs * delta
      if (!is.null(fixed_effects)) blended <- blended + fixed_effects
      blended
    } else {
      list(delta = delta, rs = rs,
            fixed_effects = if (!is.null(fixed_effects)) fixed_effects else NULL)
    }
  }
    )
    module
  }
})

ResidualPhyloDAE <- function(...) ResidualPhyloDAE_module()(...)


# ---- ColumnGraphNet: one route for every measured column ----------------------
#
# Each row enters as [value * visible | visible | covariates]. `visible` is 1
# only for cells the network may read, so the cell being predicted (corrupted in
# training, held out in calibration, missing in prediction) is always hidden
# together with its placeholder value. Traits and covariates share one encoder.
#
#   delta = baseline + column part (own row) + graph part (related species)
#
# The baseline is added, never read. Its mean equals the measured value at cells
# it was fitted to, so as an input it hands the network the answer in training.
# Training therefore also needs out-of-fold baseline means: see
# .crossfit_baseline_mu(). Both output layers start at zero, so delta starts at
# the baseline. The forward signature matches ResidualPhyloDAE.
# With `blocks` > 1 the hidden units are those of several small networks side by
# side (R/network_inputs.R), and only the weights inside each one are kept.
BlockLinear_module <- local({
  module <- NULL
  function() {
    if (is.null(module)) module <<- torch::nn_module(
      "BlockLinear",
      initialize = function(blocks, width) {
        self$weight <- torch::nn_parameter(torch::torch_zeros(blocks, width, width))
        self$bias <- torch::nn_parameter(torch::torch_zeros(blocks, width))
      },
      forward = function(h) {
        size <- self$bias$shape
        h <- h$view(c(-1L, size))$transpose(1L, 2L)
        out <- torch::torch_baddbmm(self$bias$unsqueeze(2L), h, self$weight$transpose(2L, 3L))
        out$transpose(1L, 2L)$reshape(c(-1L, prod(size)))
      }
    )
    module
  }
})
BlockLinear <- function(...) BlockLinear_module()(...)

ColumnGraphNet_module <- local({
  module <- NULL
  function() {
    if (is.null(module)) module <<- torch::nn_module(
  "ColumnGraphNet",
  initialize = function(input_dim, hidden_dim, n_user_cov = 0L,
                        n_gnn_layers = 0L, n_heads = 4L, ffn_mult = 4L,
                        dropout = 0.10, blocks = 1L) {
    self$p <- as.integer(input_dim)
    self$blocks <- as.integer(blocks)
    self$n_user_cov <- as.integer(n_user_cov)
    self$n_gnn_layers <- as.integer(n_gnn_layers)
    self$enc1 <- torch::nn_linear(2L * self$p + self$n_user_cov, hidden_dim)
    self$enc2 <- if (self$blocks > 1L) BlockLinear(self$blocks, as.integer(hidden_dim / self$blocks)) else torch::nn_linear(hidden_dim, hidden_dim)
    self$column_out <- torch::nn_linear(hidden_dim, self$p)
    torch::nn_init_zeros_(self$column_out$weight)
    torch::nn_init_zeros_(self$column_out$bias)
    if (self$n_gnn_layers > 0L) {
      self$transformer_blocks <- torch::nn_module_list(lapply(
        seq_len(self$n_gnn_layers), function(i) {
          GraphTransformerBlock(hidden_dim = as.integer(hidden_dim),
                                n_heads = as.integer(n_heads),
                                ffn_mult = as.integer(ffn_mult),
                                dropout = dropout)
        }
      ))
      self$graph_out <- torch::nn_linear(hidden_dim, self$p)
      torch::nn_init_zeros_(self$graph_out$weight)
      torch::nn_init_zeros_(self$graph_out$bias)
    }
    self$drop <- torch::nn_dropout(dropout)
  },

  forward = function(x, coords, covs, adj, obs_to_species = NULL,
                     D_sq = NULL, visible = NULL) {
    # covs = [baseline mean (p) | corruption indicator (1) | user covariates].
    # coords and the indicator are not used.
    # No mask given: nothing is known to be measured, so nothing is read.
    if (is.null(visible)) visible <- torch::torch_zeros_like(x) > 0
    seen <- visible$to(dtype = x$dtype)
    parts <- list(torch::torch_where(visible, x, torch::torch_zeros_like(x)),
                  seen)
    if (self$n_user_cov > 0L) {
      parts[[3L]] <- covs$narrow(2L, self$p + 2L, self$n_user_cov)
    }
    h <- self$drop(torch::nnf_relu(self$enc1(torch::torch_cat(parts, dim = 2L))))
    h <- torch::nnf_relu(self$enc2(h))
    delta <- covs$narrow(2L, 1L, self$p) + self$column_out(h)

    if (self$n_gnn_layers > 0L) {
      multi_obs <- !is.null(obs_to_species)
      h0 <- if (multi_obs) {
        scatter_mean(h, obs_to_species, as.integer((D_sq %||% adj)$size(1)))
      } else {
        h
      }
      h_graph <- h0
      for (l in seq_len(self$n_gnn_layers)) {
        h_graph <- self$transformer_blocks[[l]](h_graph, adj, D_sq = D_sq)
      }
      graph_part <- self$graph_out(h_graph - h0)
      if (multi_obs) graph_part <- graph_part$index_select(1L, obs_to_species)
      delta <- delta + graph_part
    }

    delta
  }
    )
    module
  }
})

ColumnGraphNet <- function(...) ColumnGraphNet_module()(...)


# ---- Internal: scatter_mean for aggregation ----------------------------------
# Computes the mean of src rows for each group defined by index.
# src:   (n_obs x dim) tensor
# index: (n_obs,) long tensor with values in 1..n_groups (1-indexed, R convention)
# n_groups: integer, number of output groups (species)
# Returns: (n_groups x dim) tensor

scatter_mean <- function(src, index, n_groups) {
  dim <- as.integer(src$size(2))
  device <- src$device

  # Sum via scatter_add
  out <- torch::torch_zeros(c(n_groups, dim), dtype = src$dtype, device = device)
  idx_expand <- index$unsqueeze(2L)$expand(c(-1L, dim))
  out$scatter_add_(1L, idx_expand, src)

  # Count per group
  ones <- torch::torch_ones(c(src$size(1), 1L), dtype = src$dtype, device = device)
  counts <- torch::torch_zeros(c(n_groups, 1L), dtype = src$dtype, device = device)
  idx_count <- index$unsqueeze(2L)
  counts$scatter_add_(1L, idx_count, ones)
  counts <- counts$clamp(min = 1)  # avoid division by zero

  out / counts
}

# ---------------------------------------------------------------------------
# ColumnNetEnsemble: mean of several ColumnGraphNets
# ---------------------------------------------------------------------------
#
# One network overfits; the mean of the networks trained on the five folds errs
# less and depends less on the seed. In training mode (stochastic draws) one
# network, picked at random, answers for each call, so draws also carry the
# difference between networks. `res_raw` holds the calibrated gate.
# `column_order` and `covariate_order` sort the columns by name, as in training.
# `adjust_low` and `adjust_high` bound what is added to the baseline mean. Outside
# the measured range of a predictor the networks go on in a straight line, and no
# measured value can show the gate how wrong that is.
ColumnNetEnsemble_module <- local({
  module <- NULL
  function() {
    if (is.null(module)) module <<- torch::nn_module(
      "ColumnNetEnsemble",
      initialize = function(n_nets, input_dim, gate_cap = 0.8,
                            column_order = seq_len(input_dim),
                            covariate_order = NULL, ...) {
        self$column_order <- as.integer(column_order)
        self$covariate_order <- as.integer(covariate_order)
        self$gate_cap <- gate_cap
        self$nets <- torch::nn_module_list(lapply(seq_len(n_nets), function(i) {
          ColumnGraphNet(input_dim = input_dim, ...)
        }))
        self$res_raw <- torch::nn_buffer(
          torch::torch_full(as.integer(input_dim), -1.0,
                            dtype = torch::torch_float()))
        self$p <- as.integer(input_dim)
        self$adjust_low <- torch::nn_buffer(
          torch::torch_full(self$p, -Inf, dtype = torch::torch_float()))
        self$adjust_high <- torch::nn_buffer(
          torch::torch_full(self$p, Inf, dtype = torch::torch_float()))
      },
      forward = function(x, coords, covs, adj, obs_to_species = NULL,
                         D_sq = NULL, visible = NULL) {
        n_nets <- length(self$nets)
        use <- if (self$training) {
          as.integer(torch::torch_randint(1L, n_nets + 1L, 1L)$item())
        } else {
          seq_len(n_nets)
        }
        pick <- function(t, cols) {
          t$index_select(2L, torch::torch_tensor(as.integer(cols),
                                                 dtype = torch::torch_long(),
                                                 device = t$device))
        }
        # The networks were trained with the columns in this order.
        cols <- self$column_order
        x <- pick(x, cols)
        if (!is.null(visible)) visible <- pick(visible, cols)
        by_name <- pick(covs, c(cols, self$p + 1L,
                                self$p + 1L + self$covariate_order))
        delta <- 0
        for (i in use) {
          delta <- delta + self$nets[[i]](x, coords, by_name, adj,
                                          obs_to_species, D_sq = D_sq,
                                          visible = visible)
        }
        delta <- pick(delta, order(cols))
        mu <- covs$narrow(2L, 1L, self$p)
        adjust <- torch::torch_maximum(
          torch::torch_minimum(delta / length(use) - mu, self$adjust_high),
          self$adjust_low)
        list(delta = mu + adjust,
             rs = torch::torch_sigmoid(self$res_raw)$unsqueeze(1L) * self$gate_cap,
             fixed_effects = NULL)
      }
    )
    module
  }
})

# Largest adjustment allowed in each direction, per latent column: 1.5 times the
# largest one at the measured cells, each predicted by a network that never saw
# it. A 2 x p matrix, 0 where nothing was measured.
.adjust_limits <- function(delta, mu, factor = 1.5) {
  factor * apply(delta - mu, 2L, function(x) range(0, x[is.finite(x)]))
}

ColumnNetEnsemble <- function(...) ColumnNetEnsemble_module()(...)
