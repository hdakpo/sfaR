#ifndef FRONTIER_OPT_CMAES_H
#define FRONTIER_OPT_CMAES_H

#include <RcppEigen.h>

struct CMAESHyper {
  double cc;
  double cs;
  double c1;
  double cmu;
  double damps;
  double chiN;
  double mueff; // Effective mu (stored for diagnostics)
};

struct CMAESState {
  Eigen::VectorXd m;  // mean in internal scaled coordinates
  Eigen::MatrixXd C;  // covariance matrix in internal scaled coordinates
  Eigen::VectorXd ps; // step-size evolution path
  Eigen::VectorXd pc; // covariance evolution path
  double sigma;       // global step size
};

CMAESHyper make_hyper(double mu_eff, int n);
double expected_norm_gaussian(int n);

Rcpp::List cmaes_cpp(Rcpp::Function fn, Rcpp::NumericVector start,
                     bool maximize, Rcpp::Nullable<Rcpp::List> control);

#endif // FRONTIER_OPT_CMAES_H
