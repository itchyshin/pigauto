# The training loop of the column networks as one compiled torch function. ----------------
#
# The networks are small (64 hidden units), so a loop in R spends nearly all its time between the
# calculations. Here all networks of a fit are trained together, one per slice of 3-d tensors, and R
# is not called between the steps. The model, loss, clipping and AdamW update are those of
# `.train_column_nets_r()`, which stays as the reference and for computers where this one does not run.
# Every parameter is a list entry of shape (networks, a, b): encoder 1, encoder 2 and output (weight,
# bias), then with graph layers the graph output, and for each layer q, k, v, out, ffn in, ffn out,
# two layer norms (weight, bias) and the log bandwidths.
.fast_network_code <- '
def linear(h: Tensor, w: List[Tensor], i: int):
  return torch.baddbmm(w[i + 1], h, w[i])

def norm(h: Tensor, w: List[Tensor], i: int):
  c = h - h.mean(2, True)
  return c / torch.sqrt((c * c).mean(2, True) + 1e-5) * w[i] + w[i + 1]

def chance(size: List[int], x: Tensor):
  # The seed does not reach the random numbers of a Mac graphics card, so they are drawn on the processor there.
  if x.device.type == "mps":
    return torch.rand(size).to(x.device)
  return torch.rand(size, device=x.device)

def dropout(h: Tensor, p: float):
  if p <= 0.0:
    return h
  if p >= 1.0:
    return h * 0.0
  return h * (chance(h.size(), h) >= p).to(h.dtype) / (1.0 - p)

def predict(x: Tensor, vis: Tensor, mu: Tensor, cov: Tensor, w: List[Tensor], layers: int, species: Tensor, n_species: int,
            d2: Tensor, heads: int, drop: float):
  v = vis.to(x.dtype)
  M = v.size(0)
  n = v.size(1)
  h = torch.relu(linear(torch.cat([torch.where(vis, x, torch.zeros_like(x)), v, cov.expand([M, n, cov.size(2)])], 2), w, 0))
  h = dropout(h, drop)
  h = torch.relu(linear(h, w, 2))
  add = linear(h, w, 4)
  if layers > 0:
    D = h.size(2)
    d = D // heads
    h0 = h
    if n_species > 0:
      size = torch.zeros([n_species], device=x.device).index_add(0, species, torch.ones([n], device=x.device))
      h0 = torch.zeros([M, n_species, D], device=x.device).index_add(1, species, h) / torch.clamp(size, min=1.0).view(1, n_species, 1)
    S = h0.size(1)
    g = h0
    for l in range(layers):
      a = 8 + 17 * l
      z = norm(g, w, a + 12)
      q = linear(z, w, a).view(M, S, heads, d).transpose(1, 2)
      k = linear(z, w, a + 2).view(M, S, heads, d).transpose(1, 2)
      u = linear(z, w, a + 4).view(M, S, heads, d).transpose(1, 2)
      b = torch.log1p(torch.exp(w[a + 16])).view(M, heads, 1, 1)
      att = torch.softmax(torch.matmul(q, k.transpose(2, 3)) / math_sqrt(d) - d2 / (2.0 * b * b + 1e-8), 3)
      att = dropout(att, drop)
      g = g + linear(torch.matmul(att, u).transpose(1, 2).reshape(M, S, D), w, a + 6)
      z = linear(torch.gelu(linear(norm(g, w, a + 14), w, a + 8)), w, a + 10)
      g = g + dropout(z, drop)
    part = linear(g - h0, w, 6)
    if n_species > 0:
      part = part.index_select(1, species)
    add = add + part
  return add

def math_sqrt(d: int):
  return float(d) ** 0.5

def train(x: Tensor, truth: Tensor, mu: Tensor, cov: Tensor, can_hide: Tensor, seen: Tensor, has_truth: Tensor, trait_of: Tensor,
          first_col: Tensor, col_weight: Tensor, is_binary: Tensor, any_binary: bool, cat_start: List[int], cat_len: List[int],
          layers: int, species: Tensor, n_species: int, d2: Tensor, heads: int, par: List[Tensor], m1: List[Tensor], m2: List[Tensor],
          step: Tensor, rates: List[float], decay: float, hide_share: float, shrink: float, clip: float, drop: float, own: bool):
  M = seen.size(0)
  n = seen.size(1)
  p = seen.size(2)
  T = first_col.size(0)
  rec = torch.zeros([M], device=x.device)
  shr = torch.zeros([M], device=x.device)
  any_hidden = torch.zeros([M], device=x.device)
  for now in rates:
    hide = chance([M, n, T], x) < hide_share
    if T > 1:
      one = torch.clamp(torch.floor(chance([M, n, 1], x) * T), max=T - 1.0) == torch.arange(T, device=x.device).view(1, 1, T)
      hide = torch.where(chance([M, n, 1], x) < 0.5, one, hide)
    hide = hide.index_select(2, trait_of)
    visible = seen.logical_and(hide.logical_not())
    if own:
      hide = can_hide
    else:
      hide = hide.logical_and(can_hide)
      visible = seen.logical_and(hide.logical_not())
    w: List[Tensor] = []
    for q in par:
      w.append(q.detach().requires_grad_(True))
    add = predict(x, visible, mu, cov, w, layers, species, n_species, d2, heads, drop)
    pred = mu + add
    e = (pred - truth) ** 2
    if any_binary:
      e = torch.where(is_binary, torch.binary_cross_entropy_with_logits(pred, truth.expand_as(pred), reduction=0), e)
    if len(cat_start) > 0:
      parts: List[Tensor] = []
      at = 0
      for g in range(len(cat_start)):
        if cat_start[g] > at:
          parts.append(e.narrow(2, at, cat_start[g] - at))
        parts.append(-truth.narrow(2, cat_start[g], cat_len[g]) * torch.log_softmax(pred.narrow(2, cat_start[g], cat_len[g]), 2))
        at = cat_start[g] + cat_len[g]
      if at < p:
        parts.append(e.narrow(2, at, p - at))
      e = torch.cat(parts, 2)
    f = hide.to(x.dtype)
    hidden = f.sum(1)
    fs = hide.logical_and(has_truth).to(x.dtype)
    traits = (hidden.index_select(1, first_col) > 0).to(x.dtype).sum(1)
    r = ((e * fs).sum(1) / torch.clamp(fs.sum(1), min=1.0) * col_weight).sum(1) / torch.clamp(traits, min=1.0)
    s = (add * add * f).sum([1, 2]) / torch.clamp(hidden.sum(1), min=1.0)
    grads = torch.autograd.grad([(r + shrink * s).sum()], w)
    size = torch.zeros([M], device=x.device)
    gs: List[Tensor] = []
    for g in grads:
      assert g is not None
      gs.append(g)
      size = size + (g * g).sum([1, 2])
    size = torch.sqrt(size)
    ok = torch.isfinite(size).logical_and(traits > 0)
    step = step + ok.to(step.dtype)
    scale = torch.clamp(clip / (size + 1e-6), max=1.0).view(M, 1, 1)
    b1 = (1.0 - torch.pow(0.9, step)).view(M, 1, 1)
    b2 = (1.0 - torch.pow(0.999, step)).view(M, 1, 1)
    ok = ok.view(M, 1, 1)
    for i in range(len(par)):
      gi = gs[i] * scale
      a1 = 0.9 * m1[i] + 0.1 * gi
      a2 = 0.999 * m2[i] + 0.001 * gi * gi
      new = par[i] * (1.0 - now * decay) - now * (a1 / b1) / (torch.sqrt(a2 / b2) + 1e-8)
      m1[i] = torch.where(ok, a1, m1[i])
      m2[i] = torch.where(ok, a2, m2[i])
      par[i] = torch.where(ok, new, par[i])
    rec = r.detach()
    shr = s.detach()
    any_hidden = traits
  return par, m1, m2, step, rec, shr, any_hidden
'

.fast_network <- local({
  unit <- NULL
  function() {
    if (is.null(unit)) unit <<- torch::jit_compile(.fast_network_code)
    unit
  }
})

# The parameters of a ColumnGraphNet in the order of the compiled code, as list(tensor, kind).
# Kinds: "w" weights (transposed there), "b" one row.
.net_parameters <- function(net) {
  pair <- function(l, kind = "w") list(list(l$weight, kind), list(l$bias, "b"))
  out <- c(pair(net$enc1), pair(net$enc2), pair(net$column_out))
  if (net$n_gnn_layers > 0L) {
    out <- c(out, pair(net$graph_out))
    for (l in seq_len(net$n_gnn_layers)) {
      b <- net$transformer_blocks[[l]]
      out <- c(out, pair(b$q_proj), pair(b$k_proj), pair(b$v_proj), pair(b$out_proj), pair(b$ffn_in), pair(b$ffn_out),
               pair(b$ln_attn, "b"), pair(b$ln_ffn, "b"), list(list(b$log_bandwidth, "b")))
    }
  }
  out
}

# How the compiled loss treats each latent column.
.column_loss_plan <- function(trait_map) {
  p <- sum(lengths(lapply(trait_map, `[[`, "latent_cols")))
  trait_of <- integer(p); weight <- rep(1, p); binary <- logical(p); cat_start <- cat_len <- integer(0)
  for (j in seq_along(trait_map)) {
    lc <- trait_map[[j]]$latent_cols; trait_of[lc] <- j
    switch(trait_map[[j]]$type,
      multi_proportion = weight[lc] <- 1 / length(lc),
      binary = binary[lc] <- TRUE,
      zi_count = { weight[lc] <- 0.5; binary[lc[1L]] <- TRUE },
      categorical = { cat_start <- c(cat_start, lc[1L] - 1L); cat_len <- c(cat_len, length(lc)) })
  }
  first <- vapply(trait_map, function(tm) as.integer(tm$latent_cols[1L]), 1L, USE.NAMES = FALSE)
  up <- order(cat_start)
  list(trait_of = trait_of, first = first, weight = weight, binary = binary, cat_start = cat_start[up], cat_len = cat_len[up])
}

#' Train the column networks with the compiled loop
#'
#' @param nets Untrained ColumnGraphNets of one shape. They are not changed here, see `.train_in_parts()`.
#' @param can_hide,seen Lists with one logical matrix (n x p) for each network: training cells, and cells it may read.
#' @return A list: `history`, the losses of each network at every `eval_every` epochs, and `finish()`, which gives the networks
#'   their trained parameters.
#' @noRd
.train_column_nets_fast <- function(nets, t_X, t_loss, t_mu, t_covariates, can_hide, seen, trait_map, t_obs_to_sp, t_D_sq,
                                    rates, weight_decay, corruption_rate, lambda_shrink, clip_norm, eval_every, device, verbose = FALSE, reads_cov = NULL) {
  # The fuser of torch would compile parts for the graphics card with a library that R's torch does not
  # always find. It gave no speed here, so it stays off.
  withr::local_envvar(PYTORCH_TENSOREXPR_FALLBACK = "1")
  code <- .fast_network(); one <- torch::jit_scalar
  layers <- nets[[1L]]$n_gnn_layers; heads <- if (layers) nets[[1L]]$transformer_blocks[[1L]]$n_heads else 1L
  slices <- length(nets)
  number <- function(x) torch::torch_tensor(x, dtype = torch::torch_float(), device = device)
  index <- function(x) torch::torch_tensor(as.integer(x), dtype = torch::torch_long(), device = device)
  flags <- function(x) torch::torch_tensor(x, dtype = torch::torch_bool(), device = device)
  cells <- function(x) torch::torch_stack(lapply(x, flags))
  plan <- .column_loss_plan(trait_map)
  # (one number that is not finite would spoil every sum: a cell without a value or a baseline is not scored)
  fine <- torch::torch_isfinite(t_mu); known <- torch::torch_isfinite(t_loss)$logical_and(fine)
  t_mu <- torch::torch_where(fine, t_mu, torch::torch_zeros_like(t_mu))
  empty <- torch::torch_zeros(c(1L, 1L), device = device)
  cov <- if (is.null(t_covariates)) torch::torch_zeros(c(1L, t_X$size(1), 0L), device = device) else t_covariates$unsqueeze(1L)
  if (!is.null(reads_cov) && !is.null(t_covariates)) cov <- cov * number(do.call(rbind, reads_cov) + 0)$unsqueeze(2L)
  each <- lapply(nets, .net_parameters)
  kinds <- vapply(each[[1L]], `[[`, "", 2L)
  torch::with_no_grad({
    par <- lapply(seq_along(kinds), function(i) {
      torch::torch_stack(lapply(each, function(e) if (kinds[i] == "w") e[[i]][[1L]]$t() else e[[i]][[1L]]$unsqueeze(1L)))
    })
  })
  m1 <- lapply(par, torch::torch_zeros_like); m2 <- lapply(par, torch::torch_zeros_like)
  step <- torch::torch_zeros(slices, device = device)
  args <- list(t_X$unsqueeze(1L), torch::torch_where(known, t_loss, torch::torch_zeros_like(t_loss))$unsqueeze(1L), t_mu$unsqueeze(1L), cov,
    cells(can_hide), cells(seen), known$unsqueeze(1L), index(plan$trait_of - 1L), index(plan$first - 1L), number(plan$weight),
    flags(plan$binary), one(any(plan$binary)), plan$cat_start, plan$cat_len, one(as.integer(layers)),
    if (is.null(t_obs_to_sp)) index(0L) else t_obs_to_sp - 1L,
    one(if (layers && !is.null(t_obs_to_sp)) as.integer(t_D_sq$size(1)) else 0L), if (layers) t_D_sq else empty, one(as.integer(heads)))
  # (the opt-in of .local_train_threads(): 2 torch threads for the loop below only; without graph layers, as tested)
  two <- .thread_state$train
  if (!is.null(two) && layers == 0L && t_X$device$type == "cpu" && !parallelly::isForkedChild()) {
    old <- .torch_get()
    withr::defer(.torch_set(old))
    .torch_set(two)
  }
  history <- .no_losses(); done <- 0L; total <- length(rates); steps <- 10L
  while (done < total) {
    # (a call cannot be interrupted, so it is kept to about 2 seconds, where a step is shorter than that)
    to <- min(total, done + steps, (done %/% eval_every + 1L) * eval_every); began <- proc.time()[[3L]]
    r <- do.call(code$train, c(args, list(par, m1, m2, step, rates[(done + 1L):to], one(weight_decay), one(corruption_rate),
                                          one(lambda_shrink), one(clip_norm), one(nets[[1L]]$drop$p), one(!is.null(reads_cov)))))
    par <- r[[1L]]; m1 <- r[[2L]]; m2 <- r[[3L]]; step <- r[[4L]]
    steps <- as.integer(max(1, min(100, 2 * (to - done) / max(proc.time()[[3L]] - began, 1e-3)))); done <- to
    if (done %% eval_every == 0L) {
      new <- data.frame(epoch = done, loss_rec = as.numeric(r[[5L]]$cpu()), loss_shrink = as.numeric(r[[6L]]$cpu()), lr = rates[done])
      history <- rbind(history, new[as.numeric(r[[7L]]$cpu()) > 0, ])
      if (verbose) message(sprintf("%d networks | epoch %4d | rec %.4f | lr %.1e", slices, done, mean(new$loss_rec), rates[done]))
    }
  }
  list(history = history, finish = function() torch::with_no_grad(for (s in seq_len(slices)) for (i in seq_along(kinds)) {
    x <- par[[i]][s, , , drop = FALSE]$squeeze(1L)
    each[[s]][[i]][[1L]]$copy_(if (kinds[i] == "w") x$t() else x$squeeze(1L))
  }))
}

# Trains `nets` with the compiled loop, or in R where that one does not run. Returns the losses averaged over the networks.
.train_column_nets <- function(nets, ..., t_coords, t_adj, t_D_sq, device, verbose, fast = getOption("pigauto.fast_network", TRUE)) {
  layers <- nets[[1L]]$n_gnn_layers
  history <- NULL
  if (isTRUE(fast) && (!layers || !is.null(t_D_sq))) {
    # Attention needs species x species numbers for every head and network: with many species, fewer networks at once.
    together <- if (layers) max(1L, floor(5e7 / (nets[[1L]]$transformer_blocks[[1L]]$n_heads * as.numeric(t_D_sq$size(1))^2))) else length(nets)
    history <- tryCatch(.train_in_parts(nets, together, ..., t_D_sq = t_D_sq, device = device, verbose = verbose), error = function(e) {
      if (verbose) message("The compiled training loop did not run here (", conditionMessage(e), "), so the network is trained in R, which is slower.")
      NULL
    })
  }
  if (is.null(history)) {
    history <- .train_column_nets_r(nets, ..., t_coords = t_coords, t_adj = t_adj, t_D_sq = t_D_sq, device = device, verbose = verbose)
  }
  if (!nrow(history)) return(history)
  stats::aggregate(history[-1L], history["epoch"], mean)
}

# Trains the networks `together` at a time and gives them their parameters.
.train_in_parts <- function(nets, together, can_hide, seen, reads_cov = NULL, ...) {
  parts <- split(seq_along(nets), (seq_along(nets) - 1L) %/% together)
  done <- lapply(parts, function(i) .train_column_nets_fast(nets[i], can_hide = can_hide[i], seen = seen[i], reads_cov = reads_cov[i], ...))
  # (only now, so that a part that fails leaves all networks untrained for the loop in R)
  for (part in done) part$finish()
  do.call(rbind, lapply(done, `[[`, "history"))
}

# The same training in plain R, one network after the other.
.train_column_nets_r <- function(nets, t_X, t_loss, t_mu, t_covariates, can_hide, seen, trait_map, t_coords, t_adj, t_obs_to_sp,
                                 t_D_sq, rates, weight_decay, corruption_rate, lambda_shrink, clip_norm, eval_every, device, verbose = FALSE, reads_cov = NULL) {
  flags <- function(x) torch::torch_tensor(x, dtype = torch::torch_bool(), device = device)
  covs <- make_covs_tensor(t_mu, torch::torch_zeros(c(t_X$size(1), 1L), device = device), t_covariates)
  history <- .no_losses()
  for (k in seq_along(nets)) {
    model <- nets[[k]]; visible <- flags(seen[[k]])
    if (!is.null(reads_cov) && !is.null(t_covariates)) {
      covs <- make_covs_tensor(t_mu, torch::torch_zeros(c(t_X$size(1), 1L), device = device),
                               t_covariates * torch::torch_tensor(reads_cov[[k]] + 0, device = device)$unsqueeze(1L))
    }
    opt <- torch::optim_adamw(model$parameters, lr = rates[1L], weight_decay = weight_decay)
    model$train()
    for (epoch in seq_along(rates)) {
      unread <- .column_hide(nrow(can_hide[[k]]), ncol(can_hide[[k]]), trait_map, corruption_rate)
      hide <- if (is.null(reads_cov)) unread & can_hide[[k]] else can_hide[[k]]
      if (is.null(reads_cov)) unread <- hide
      if (!any(hide)) next
      hide <- flags(hide); unread <- flags(unread)
      opt$param_groups[[1]]$lr <- rates[epoch]
      opt$zero_grad()
      delta <- model(t_X, t_coords, covs, t_adj, t_obs_to_sp, D_sq = t_D_sq, visible = visible & !unread)
      loss_rec <- compute_mixed_loss(delta, t_loss, hide, trait_map)
      loss_shrink <- torch::torch_mean((delta - t_mu)[hide]$pow(2))
      (loss_rec + lambda_shrink * loss_shrink)$backward()
      if (all_grads_finite(model$parameters)) {
        torch::nn_utils_clip_grad_norm_(model$parameters, max_norm = clip_norm)
        opt$step()
      }
      if (epoch %% eval_every == 0L) {
        history <- rbind(history, data.frame(epoch = epoch, loss_rec = as.numeric(loss_rec$item()),
                                             loss_shrink = as.numeric(loss_shrink$item()), lr = rates[epoch]))
        if (verbose) message(sprintf("network %d/%d | epoch %4d | rec %.4f | lr %.1e", k, length(nets), epoch,
                                     as.numeric(loss_rec$item()), rates[epoch]))
      }
    }
  }
  history
}

.no_losses <- function() data.frame(epoch = integer(0), loss_rec = double(0), loss_shrink = double(0), lr = double(0))
