
//Author: Manos Papadakis

// #define ARMA_64BIT_WORD
#include <RcppArmadillo.h>
#include <stdexcept>
#include "rangen2.h"
using namespace Rcpp;
using namespace std;
using namespace arma;

using std::sort;

//[[Rcpp::export(signature = {n, Lam, seed = new.seed()})]]
NumericMatrix rbing(size_t n, NumericVector Lam, SEXP seed) {

  Rcpp::XPtr<rangen2::Seed> rng(seed);
  // Local, so the globals are not left pointing at R's seed object.
  rangen2::Norm rnorm;
  rangen2::rUniform runif(0, 1);
  rnorm.setSeed(rng.get());
  runif.setSeed(rng.get());

  // Every element of 1 + 2 * lam must be positive. SigACG below is
  // sqrt(1 / (1 + 2 * lam)); a non-positive entry makes it NaN, lratio NaN, and
  // `log(sunif()) < NaN` is always false - so the rejection loop below never
  // increments i and the function spins forever. A non-finite lam does the same
  // through Inf * 0 in the dot product. Checked before the loop, where it can
  // still be reported.
  for (R_xlen_t j = 0; j < Lam.size(); ++j)
  {
    const double v = Lam[j];
    if (!R_finite(v) || 1.0 + 2.0 * v <= 0.0)
      throw std::invalid_argument(
          "rbing: every Lam must be finite and greater than -0.5, so that "
          "1 + 2 * Lam stays positive (element " + std::to_string(j + 1) +
          " is " + std::to_string(v) + ")");
  }

  // lam are the q - 1 non zero eigenvalues
  NumericVector llam_full=clone(Lam);
  sort(llam_full.begin(),llam_full.end(),std::greater<double>()); // sort the eigenvalues in desceding order
  llam_full.push_back(0);
  const size_t qa = llam_full.size();
  rowvec lam_full(llam_full.begin(),qa,false);
  NumericMatrix x(n,qa);
  mat X(x.begin(),n,qa,false);
  rowvec sigacginv = 1 + 2 * lam_full,SigACG = sqrt( 1 / sigacginv ),y2(qa),yp(qa),y(qa);
  const double qa2 = qa/2.0,tmp = -qa2 * log(qa) + 0.5 * (qa - 1);
  double lratio;
  for (size_t i=0;i < n;) {
    for(size_t j=0;j<qa;++j){
      yp[j]=SigACG[j]*rnorm(); // N(0, SigACG[j]) == SigACG[j] * N(0, 1)
    }
    y = yp / sqrt( sum(square(yp)) );
    y2 = square(y);
    lratio =  - dot( y2,lam_full ) + tmp + qa2 * log( dot( y2,sigacginv ) );
    if ( log(runif()) < lratio) {
      X.row(i++) = y;
    }
  }
  return x;
}

