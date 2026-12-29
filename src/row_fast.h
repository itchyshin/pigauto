#ifndef PIGAUTO_ROW_FAST_H
#define PIGAUTO_ROW_FAST_H
#define EIGEN_DONT_PARALLELIZE
#include <RcppEigen.h>
#include <vector>
#include <cmath>
using Eigen::MatrixXd;
using Eigen::VectorXd;

namespace rowfast {
struct RowPlan {
  int n, K, p, S, G, D, q, nb, E, N, np, ng, root; bool slopes; bool values_only = false;   // (true: down() gives no scores)
  std::vector<long> code; std::vector<int> pat; std::vector<double> pn;          // patterns
  std::vector<double> X, Y0, z; std::vector<int> sp, grp;                       // rows
  std::vector<double> Sxx, Sxy, Syy;                                            // per pattern
  std::vector<int> gsp, gpat, ggrp, rowg; std::vector<double> gn, gz, gzz, gx, gzx, gy, gzy;  // sums of rows
  std::vector<int> parent, child, tipedge; std::vector<double> len, depth, prior;
  // work space
  std::vector<double> wi, ldw, L, H, V, P, M, Ch, mC, mF, tC, tF, xm, vv, Uw, UB, uv, um, Ec, gr, sw, res;
};

struct Eff { MatrixXd B, BL; VectorXd b; bool ok; };
// the two walks of the tree, for the sizes compiled in row_fast_small.cpp and row_fast_large.cpp
template<int DD> void up(RowPlan& pl, const double* SPp, const double* SSp, int what, double& ld);
template<int DD> void down(RowPlan& pl, const Eff& e_, MatrixXd& oP, MatrixXd& oS);
}  // namespace rowfast
#endif
