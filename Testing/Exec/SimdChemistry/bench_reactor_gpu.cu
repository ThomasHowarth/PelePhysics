// The reactor chemistry kernels of chem_kernels.H on the GPU, one cell of
// amrex::Real per thread, against the generated code called as fKernelSpec
// and RTY2JAC. A plain launch stands in for amrex::ParallelFor.
#include "reactor_data.H"
#include "chem_kernels.H"

#define CHECK(x)                                                               \
  do {                                                                         \
    cudaError_t e = (x);                                                       \
    if (e != cudaSuccess) {                                                    \
      std::printf("%s:%d %s\n", __FILE__, __LINE__, cudaGetErrorString(e));    \
      std::exit(1);                                                            \
    }                                                                          \
  } while (0)

template <typename F>
__global__ void __launch_bounds__(128)
launch(int n, F f)
{
  const int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) f(i);
}

struct RefRhs
{
  int n;
  const double *rhoY, *T, *rhoe, *rhoesrc, *rYs;
  double *ydot, *Tdot;
  __device__ void operator()(int i) const
  {
    reference_rhs(i, n, rhoY, T, rhoe, rhoesrc, rYs, ydot, Tdot);
  }
};

struct RefJac
{
  int n;
  const double *rho, *T, *Y;
  double* J;
  int consP;
  __device__ void operator()(int i) const { reference_jac(i, n, rho, T, Y, J, consP); }
};

template <typename T>
T*
to_device(const std::vector<T>& v)
{
  T* p;
  CHECK(cudaMalloc(&p, v.size() * sizeof(T)));
  CHECK(cudaMemcpy(p, v.data(), v.size() * sizeof(T), cudaMemcpyHostToDevice));
  return p;
}

int main()
{
  const int n = 1 << 18;
  States s(n);
  double *rhoY = to_device(s.rhoY), *Tg = to_device(s.Tguess), *rhoe = to_device(s.rhoe),
         *src = to_device(s.rhoesrc), *rYs = to_device(s.rYs), *rho = to_device(s.rho),
         *T = to_device(s.T), *Y = to_device(s.Y);
  std::vector<double> ydot(size_t(n) * (NS + 1)), J(size_t(n) * NJ);
  double* d_ydot = to_device(ydot);
  double* d_J = to_device(J);
  int* d_it = to_device(std::vector<int>(n));
  cudaEvent_t e0, e1;
  cudaEventCreate(&e0);
  cudaEventCreate(&e1);
  const int threads = 128, blocks = (n + threads - 1) / threads;

  // Runs f, times it, returns its outputs from the device
  auto run = [&](const char* name, auto f, double* out, std::vector<double>& res,
                 const std::vector<double>* ref) {
    cudaFuncAttributes a;
    CHECK(cudaFuncGetAttributes(&a, launch<decltype(f)>));
    launch<<<blocks, threads>>>(n, f);
    CHECK(cudaDeviceSynchronize());
    const int reps = 5;
    cudaEventRecord(e0);
    for (int r = 0; r < reps; ++r) launch<<<blocks, threads>>>(n, f);
    cudaEventRecord(e1);
    CHECK(cudaEventSynchronize(e1));
    float ms;
    cudaEventElapsedTime(&ms, e0, e1);
    CHECK(cudaMemcpy(res.data(), out, res.size() * sizeof(double), cudaMemcpyDeviceToHost));
    std::printf("%-32s %8.2f ns/cell  %3d regs  %5zu B local", name,
                1e6 * ms / (double(reps) * n), a.numRegs, a.localSizeBytes);
    if (ref) std::printf("  max diff %.1e", max_diff(*ref, res, n));
    std::printf("\n");
  };

  std::vector<double> ydot_ref(ydot.size()), J_ref(J.size());
  run("rhs: generated", RefRhs{n, rhoY, Tg, rhoe, src, rYs, d_ydot, d_ydot + size_t(n) * NS},
      d_ydot, ydot_ref, nullptr);
  run("rhs: template", RhsKernel<1, false>{{}, n, rhoY, Tg, rhoe, src, rYs, d_ydot,
                                             d_ydot + size_t(n) * NS, d_it},
      d_ydot, ydot, &ydot_ref);
  run("rhs: template, mixture poly", RhsKernel<1, true>{{}, n, rhoY, Tg, rhoe, src, rYs, d_ydot,
                                                         d_ydot + size_t(n) * NS, d_it},
      d_ydot, ydot, &ydot_ref);
  for (int consP : {0, 1}) {
    std::printf("consP = %d\n", consP);
    run("jacobian: generated", RefJac{n, rho, T, Y, d_J, consP}, d_J, J_ref, nullptr);
    run("jacobian: template", JacKernel<1>{{}, n, rho, T, Y, d_J, consP}, d_J, J, &J_ref);
  }
}
