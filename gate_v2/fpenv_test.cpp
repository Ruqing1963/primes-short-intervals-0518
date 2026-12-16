// do libm results differ between the main thread and OpenMP worker threads (x87 control word)?
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>
#include <omp.h>
#include <float.h>
static unsigned short cw() { unsigned short w; __asm__("fnstcw %0" : "=m"(w)); return w; }
int main() {
    const int N = 200000;
    std::vector<double> X(N);
    unsigned long long z = 88172645463325252ULL;
    for (int i = 0; i < N; i++) { z ^= z << 13; z ^= z >> 7; z ^= z << 17; X[i] = 0.01 + 3.0 * (z >> 11) * (1.0 / 9007199254740992.0); }
    int T = 4; omp_set_num_threads(T);
    std::vector<std::vector<double>> E(T, std::vector<double>(N)), L(T, std::vector<double>(N)), P(T, std::vector<double>(N)), S(T, std::vector<double>(N));
    std::vector<unsigned short> CW(T);
    #pragma omp parallel
    {
        int t = omp_get_thread_num(); CW[t] = cw();
        for (int i = 0; i < N; i++) { volatile double x = X[i]; E[t][i] = std::exp(x); L[t][i] = std::log(x); P[t][i] = std::pow(x, 0.37 + x); S[t][i] = std::sqrt(x); }
    }
    for (int t = 0; t < T; t++) {
        int de = 0, dl = 0, dp = 0, ds = 0;
        for (int i = 0; i < N; i++) { de += E[t][i] != E[0][i]; dl += L[t][i] != L[0][i]; dp += P[t][i] != P[0][i]; ds += S[t][i] != S[0][i]; }
        std::printf("thread %d: x87 control word 0x%04x; results differing from thread 0 of %d: exp %d, log %d, pow %d, sqrt %d\n", t, CW[t], N, de, dl, dp, ds);
    }
    return 0;
}
