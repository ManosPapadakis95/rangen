
//Author: Manos Papadakis

// #define ARMA_64BIT_WORD
#include <RcppArmadillo.h>
#include "rangen.h"
using namespace Rcpp;
using namespace std;
using namespace arma;

using std::sort;

//[[Rcpp::export(signature = {n, Lam, seed = new.seed()})]]
NumericMatrix rbing(size_t n, NumericVector Lam, SEXP seed) {

  Rcpp::XPtr<rangen::Seed> rng(seed);
  rangen::norm.setSeed(rng.get());
  rangen::sunif.setSeed(rng.get());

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
      yp[j]=SigACG[j]*rangen::norm(); // N(0, SigACG[j]) == SigACG[j] * N(0, 1)
    }
    y = yp / sqrt( sum(square(yp)) );
    y2 = square(y);
    lratio =  - dot( y2,lam_full ) + tmp + qa2 * log( dot( y2,sigacginv ) );
    if ( log(rangen::sunif()) < lratio) {
      X.row(i++) = y;
    }
  }
  return x;
}

