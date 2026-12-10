#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

// Armadillo sorts packets by value. The released Windows R binary uses stable
// sort_index; older Armadillo builds used by the Unix references use std::sort.
struct RankedGene { double value; std::size_t index; };
extern "C" void seq_rank(RankedGene* values, std::size_t n) {
    const auto by_value = [](const RankedGene& a, const RankedGene& b) { return a.value < b.value; };
#if defined(_WIN32)
    std::stable_sort(values, values+n, by_value);
#else
    std::sort(values, values+n, by_value);
#endif
}

#if defined(__linux__) || defined(__MINGW32__)
// The Linux and Rtools builds of matrixStats and sparseMatrixStats use double.
using MatrixStatsAccumulator = double;
#else
using MatrixStatsAccumulator = long double;
#endif

// matrixStats rowMeans2(refine=TRUE), followed by rowSds(center=mean).
extern "C" void seq_moments(const double* x, std::size_t n, double* mean, double* sd) {
    MatrixStatsAccumulator sum=0, correction=0;
    // Base R rowMeans, used for the squared deviations, has its own accumulator.
    long double deviations=0;
    for (std::size_t i=0;i<n;i++) sum+=x[i];
    const MatrixStatsAccumulator avg=sum/n;
    for (std::size_t i=0;i<n;i++) correction+=static_cast<MatrixStatsAccumulator>(x[i])-avg;
    *mean=static_cast<double>(avg+correction/n);
#if defined(__MINGW32__) && defined(__x86_64__)
    // Windows Rust threads can enter with 53-bit x87 precision. Base R uses
    // the full 64-bit significand to average the squared deviations.
    static_assert(__LDBL_MANT_DIG__ == 64, "The Windows scorer requires extended long double");
    unsigned short saved_control;
    __asm__ volatile("fnstcw %0" : "=m"(saved_control));
    const unsigned short extended_control = saved_control | 0x0300;
    __asm__ volatile("fldcw %0" : : "m"(extended_control) : "memory");
#endif
    for (std::size_t i=0;i<n;i++) {
        const double delta=x[i]-*mean;
        deviations+=delta*delta;
    }
    const double mean_deviation = static_cast<double>(deviations/n);
#if defined(__MINGW32__) && defined(__x86_64__)
    // The second input completes the division and binary64 conversion before
    // restoring this thread's original control word.
    __asm__ volatile("fldcw %0" : : "m"(saved_control), "m"(mean_deviation) : "memory");
#endif
    *sd=std::sqrt(mean_deviation*(static_cast<double>(n)/(n-1)));
}


// sparseMatrixStats uses the nonzero deviations followed by the contribution
// of implicit zeros. This changes the ordering of tied ranks on sparse input.
extern "C" void seq_sparse_moments(const double* nz, std::size_t k, std::size_t n, double* mean, double* sd) {
    MatrixStatsAccumulator sum=0, ss=0;
    for(std::size_t i=0;i<k;++i) sum+=nz[i];
    *mean=static_cast<double>(sum/n);
    for(std::size_t i=0;i<k;++i) {
        const MatrixStatsAccumulator d=nz[i]-*mean;
        #if defined(__aarch64__) || defined(__FMA__)
        ss=std::fma(d,d,ss);
#else
        ss+=d*d;
#endif
    }
    #if defined(__aarch64__) || defined(__FMA__)
    ss=std::fma(static_cast<MatrixStatsAccumulator>((n-k)*(*mean)),static_cast<MatrixStatsAccumulator>(*mean),ss);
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
