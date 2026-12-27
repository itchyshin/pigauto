# Draws of the covariance parameters without a long Markov chain

Code: `R/joint_profile_draws.R`, called by `.joint_pmm_tree_draws(sampler = "profile")`.

## Target

The joint model for K traits (columns of Y, centred and scaled) is

    Y = 1 mu' + A + E,   A ~ MN(0, R, P),   E ~ MN(0, I, Q)

with R the tree correlation matrix, P the tree covariance of the traits and Q the
non-tree covariance. P = L_P L_P' and Q = L_Q L_Q' have K(K+1)/2 parameters each,
so p = K(K+1) in all. The share of trait k is
lambda_k = P_kk / (P_kk + Q_kk): every trait has its own.

The target is the one the four chains of `sampler = "chain"` have:

    log pi(P, Q) = l_R(P, Q)                    restricted log-likelihood (means taken out)
                 + log p(correlations)          prior averaged over its spreads (hyper$mix)
                 + 1/2 sum log lambda_k (1 - lambda_k)
                 - (K+1)/2 (log|P| + log|Q|)    reference prior, `log_ref`

(the ridge on nearly singular correlation matrices is part of the second line).
Given a draw (P, Q) all gaps are drawn together by conditional simulation, as before.
Only the way to draw (P, Q) changes.

## Coordinates

Row k of a factor is written as its log length and as asinh(L_kj / L_kk), j < k. The
chains use these already. For two traits the second is exactly the Fisher z of the
correlation. The two log lengths a_k (tree) and b_k (non-tree) of trait k are
then replaced by

    t_k = log(exp(2 a_k) + exp(2 b_k))              log total variance
    q_k,  lambda_k = sin^2(pi/2 * Phi(q_k))         Phi: normal distribution function

Under Beta(1/2, 1/2), the prior of a share, Phi(q) is uniform and q is standard normal.
On the logit scale the same prior has tails exp(-|x|/2), the long arms that spoil a
normal draw at the estimate; in q the log density falls at least like -q^2/2. The log
Jacobian is, with theta = pi/2 Phi(q),

    sum_k [ log phi(q_k) - log sin(theta_k) - log cos(theta_k) ] + constant

plus that of the row coordinates. The slope in the new coordinates comes from the exact
score by the chain rule, so a tree pass gives value and slope.

## Proposal

A mixture g(v) = sum_c w_c [0.8 t_30(m_c, V_c) + 0.2 t_4(m_c, V_c)]. Two starts:

* `laplace`: one component at the highest point, V = inverse curvature.
* `profile`: for each trait k, q_k is held at a line of values around the highest point
  (up to five steps to each side, until the profile has dropped by 5). At each value the
  other p - 1 coordinates are set to their best, v(q_k), with curvature H_r. This gives a
  component with conditional covariance H_r^-1 for the rest, moving with q_k along the
  profile, and weight exp(l_p) |H_r|^(-1/2), the Laplace value of the marginal of q_k.
  With K = 1 or 2 this is close to quadrature over the share with conditional normals.
  A full grid would need (nodes)^K points; the star over one share at a time needs
  (nodes) * K, and the weights below correct what it leaves out.

Eigenvalues of a curvature below 0.2 are raised to 0.2 (no direction is wider than about
2 units in these coordinates).

## Weights and check

All points of all rounds r = 0..R are weighted against the mixture of all proposals
used so far (deterministic mixture weights; Cornuet et al. 2012):

    w_i = pi(v_i) / [ (1/(R+1)) sum_r g_r(v_i) ]

The largest min(0.2 S, 3 sqrt(S)) weights are Pareto-smoothed (Vehtari et al. 2024). The
check is k-hat < min(0.7, 1 - 1/log10(S)) and effective sample size
1 / sum(w^2) >= max(2m, 200).

If it fails, the proposal is refitted to the weighted points: weights are flattened
(w^b) until 2p effective points are left, each coordinate is unbent by a one-parameter
sinh-arcsinh map set from its 5%, 50% and 95% points, and a mixture of up to 8 clusters
along the shares is fitted (two EM steps; spreads held near the common one). At most six
such rounds. The m draws are then taken with replacement by weight.

What the check cannot see: a region that no proposal reached. The profile start is
meant to reach both ends of every share.

## Way out

If the check fails, four short Hamiltonian chains run in the same coordinates
(`.warm_chains()`). They start at weighted points with the spread these points show, and run
until split R-hat < 1.1 and at least m effective draws, the same rule as the present
chains. A message says so.

## Threshold traits

With yes/no, ordered or class traits the likelihood is itself an approximation
(expectation propagation, EP), and the fit gives no value that can be compared
between parameters (`engine$nll` is NULL). The sampler is not used there yet.
