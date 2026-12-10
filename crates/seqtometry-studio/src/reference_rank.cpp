#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

// Armadillo sort_index uses std::sort on (value,index) packets comparing only the
// value. Stable sorting tied zeros or breaking ties by gene name changes scores.
struct RankedGene { double value; std::size_t index; };
extern "C" void seq_rank(RankedGene* values, std::size_t n) {
    std::sort(values, values+n, [](const RankedGene& a, const RankedGene& b) {return a.value < b.value;});
}

// matrixStats rowMeans2(refine=TRUE), followed by rowSds(center=mean).
extern "C" void seq_moments(const double* x, std::size_t n, double* mean, double* sd) {
#if defined(__linux__) || defined(__MINGW32__)
    // Linux and Windows matrixStats accumulate rowMeans2 in double. Base R rowMeans,
    // used for squared deviations in rowSds, accumulates in long double.
    using MeanAccumulator = double;
#else
    using MeanAccumulator = long double;
#endif
    MeanAccumulator sum=0, correction=0;
    long double deviations=0;
    for (std::size_t i=0;i<n;i++) sum+=x[i];
    const MeanAccumulator avg=sum/n;
    for (std::size_t i=0;i<n;i++) correction+=static_cast<MeanAccumulator>(x[i])-avg;
    *mean=static_cast<double>(avg+correction/n);
    for (std::size_t i=0;i<n;i++) {
        const double delta=x[i]-*mean;
        deviations+=delta*delta;
    }
    *sd=std::sqrt(static_cast<double>(deviations/n)*(static_cast<double>(n)/(n-1)));
}


// sparseMatrixStats uses the nonzero deviations followed by the contribution
// of implicit zeros. This changes the ordering of tied ranks on sparse input.
extern "C" void seq_sparse_moments(const double* nz, std::size_t k, std::size_t n, double* mean, double* sd) {
    long double sum=0, ss=0;
    for(std::size_t i=0;i<k;++i) sum+=nz[i];
    *mean=static_cast<double>(sum/n);
    for(std::size_t i=0;i<k;++i) {
        const long double d=nz[i]-*mean;
        #if defined(__aarch64__) || defined(__FMA__)
        ss=std::fma(d,d,ss);
#else
        ss+=d*d;
#endif
    }
    #if defined(__aarch64__) || defined(__FMA__)
    ss=std::fma(static_cast<long double>((n-k)*(*mean)),static_cast<long double>(*mean),ss);
#else
    ss+=(n-k)*(*mean)*(*mean);
#endif
    *sd=std::sqrt(static_cast<double>(ss/(n-1)));
}

// Use the host C++ toolchain's contraction rules, as in the Rcpp kernel.
static double subtract_stride(double running, std::size_t stride, double decrement) {
#if defined(__linux__) && defined(__aarch64__)
    // Linux's optimized AArch64 Rcpp kernel fuses each stride decrement.
    return std::fma(-static_cast<double>(stride), decrement, running);
#else
    return running - stride * decrement;
#endif
}

extern "C" double seq_walk(const std::size_t* hits, std::size_t k, std::size_t n) {
    const auto center=static_cast<long>((n+1)/2);
    auto weight=[center](std::size_t rank){return std::abs(static_cast<long>(rank)+1-center);};
    double total=0, running=0, low=0, high=0;
    for(std::size_t i=0;i<k;++i) total+=weight(hits[i]);
    const double dec=1./(n-k);
    std::size_t previous=n;
    for(std::size_t i=0;i<k;++i) {
        running=subtract_stride(running,previous-hits[i]-1,dec);
        if(running<low) low=running;
        running+=weight(hits[i])/total;
        if(running>high) high=running;
        previous=hits[i];
    }
    running=subtract_stride(running,previous,dec);
    if(running<low) low=running;
    return low+high;
}
