// The same ProductionRateKernel on the GPU (no AMREX_USE_SIMD: one cell of
// amrex::Real per thread), against the generated productionRate. A plain
// kernel launch stands in for amrex::ParallelFor, which needs the AMReX
// runtime.
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>

#include "mechanism.H"
#include "production_kernel.H"

constexpr int NS = NUM_SPECIES;

#define CHECK(x)                                                               \
  do {                                                                         \
    cudaError_t e = (x);                                                       \
    if (e != cudaSuccess) {                                                    \
      std::printf("%s:%d %s\n", __FILE__, __LINE__, cudaGetErrorString(e));    \
      std::exit(1);                                                            \
    }                                                                          \
  } while (0)

__global__ void __launch_bounds__(128)
generated(int n, const double* __restrict__ T, const double* __restrict__ sc,
          double* __restrict__ wdot)
{
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  double c[NS], w[NS];
  for (int k = 0; k < NS; ++k) c[k] = sc[k * n + i];
  productionRate(w, c, T[i]);
  for (int k = 0; k < NS; ++k) wdot[k * n + i] = w[k];
}

template <typename K>
__global__ void __launch_bounds__(128)
launch(int n, K k)
{
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) k(i);
}

int main()
{
  const int n = 1 << 20;
  std::mt19937 rng(1);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  std::vector<double> T(n), sc(size_t(n) * NS);
  for (auto& t : T) t = 300.0 + 2500.0 * u(rng);
  for (auto& c : sc) c = 10.0 * std::pow(10.0, -6.0 * u(rng));
  double *dT, *dsc, *dw;
  CHECK(cudaMalloc(&dT, n * sizeof(double)));
  CHECK(cudaMalloc(&dsc, sc.size() * sizeof(double)));
  CHECK(cudaMalloc(&dw, sc.size() * sizeof(double)));
  CHECK(cudaMemcpy(dT, T.data(), n * sizeof(double), cudaMemcpyHostToDevice));
  CHECK(cudaMemcpy(dsc, sc.data(), sc.size() * sizeof(double), cudaMemcpyHostToDevice));
  std::vector<double> ref(sc.size()), out(sc.size());
  cudaEvent_t e0, e1;
  cudaEventCreate(&e0);
  cudaEventCreate(&e1);
  const int threads = 128, blocks = (n + threads - 1) / threads;
  ProductionRateKernel<> kern{{}, n, dT, dsc, dw};
  auto run = [&](const char* name, auto go, const void* fn, std::vector<double>& res) {
    cudaFuncAttributes a;
    CHECK(cudaFuncGetAttributes(&a, fn));
    go();
    CHECK(cudaDeviceSynchronize());
    const int reps = 10;
    cudaEventRecord(e0);
    for (int r = 0; r < reps; ++r) go();
    cudaEventRecord(e1);
    CHECK(cudaEventSynchronize(e1));
    float ms;
    cudaEventElapsedTime(&ms, e0, e1);
    CHECK(cudaMemcpy(res.data(), dw, res.size() * sizeof(double), cudaMemcpyDeviceToHost));
    double worst = 0.0;
    for (int s = 0; s < NS; ++s) {
      double scale = 0.0;
      for (int i = 0; i < n; ++i) scale = std::fmax(scale, std::fabs(ref[size_t(s) * n + i]));
      if (scale == 0.0) continue;
      for (int i = 0; i < n; ++i)
        worst = std::fmax(worst, std::fabs(res[size_t(s) * n + i] - ref[size_t(s) * n + i]) / scale);
    }
    std::printf("%-34s %8.3f ns/cell  %3d regs  %4zu B local  max diff %.1e\n", name,
                1e6 * ms / (double(reps) * n), a.numRegs, a.localSizeBytes, worst);
  };
  run("generated, per thread", [&] { generated<<<blocks, threads>>>(n, dT, dsc, dw); },
      (const void*)generated, ref);
  run("ProductionRateKernel<double>", [&] { launch<<<blocks, threads>>>(n, kern); },
      (const void*)launch<ProductionRateKernel<>>, out);
}
