#pragma once

#include <RcppArmadillo.h>
#include "assertions.hpp"

#ifdef _OPENMP
#include <omp.h>
#endif

namespace rangen2
{

    namespace internal
    {
        template <class T> size_t nrow(T x);
        template <class T> size_t ncol(T x);
        template <class T> size_t size(const T &x);

        template <class T>
        arma::Mat<typename std::remove_reference<typename T::value_type>::type> getArmaFrom(T x, const bool copy = true)
        {

            Assertion::has_subscript_operator<T>::check_concept();
            Assertion::has_size<T>::check_concept();

            arma::Mat<typename std::remove_reference<typename T::value_type>::type> res(x.begin(), nrow(x), ncol(x), copy);
            return res;
        }

        template <class T>
        arma::Col<typename std::remove_reference<typename T::value_type>::type> getArmaColFrom(T x, const bool copy = true)
        {

            Assertion::has_subscript_operator<T>::check_concept();
            Assertion::has_size<T>::check_concept();

            arma::Col<typename std::remove_reference<typename T::value_type>::type> res(x.begin(), size(x), copy);
            return res;
        }
    }
}