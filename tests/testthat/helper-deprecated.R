# Many tests use choices that are deprecated. Each warns once in a session, so they are
# marked as given here; test-old-parts.R empties the marks.
for (key in c("arg_n_imputations", "arg_pool_method", "arg_match_observed", "arg_pmm_K",
              "arg_safety_floor", "arg_phylo_signal_gate", "arg_phylo_signal_threshold",
              "arg_phylo_signal_method", "draws_mc_dropout", "draws_conformal",
              "draws_arg_gnn", "draws_arg_epochs", "draws_arg_missing_frac",
              "draws_arg_share_gnn", "draws_arg_reference_tree", "plot_history_gg",
              "mask_missing", "simulate_non_bm", "simulate_benchmark", "compare_methods",
              "multi_impute_analysis", "build_phylo_graph")) {
  assign(key, TRUE, envir = getFromNamespace(".said", "pigauto"))
}
rm(key)
