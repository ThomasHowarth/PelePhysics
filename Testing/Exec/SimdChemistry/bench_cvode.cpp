// CVODE on the CPU with one cell per solve (as ReactorCvode does) against
// several cells per solve, whose chemistry can then run on SIMD packs.
//
//   bench_cvode states.txt dt [shuffle]
//
// The e-reactor with the dense analytic Jacobian (denseAJ_direct) and
// ReactorCvode's CPU settings: BDF, rtol 1e-6, atol 1e-10, max order 2, 3
// Newton iterations, Jacobian age 100. Cells per solve w > 1 use a
// block-diagonal matrix and LU per cell (SUNDIALS' dense GETRF/GETRS, as
// SUNLinSol_Dense). The solve's vector holds component k of cell l at
// k * w + l. Norms: CVODE's WRMS over all w cells ("mean"), or the largest
// of the cells' own WRMS norms ("max"), which holds each cell to the
// one-cell tolerance.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <numeric>
#include <random>
#include <string>
#include <vector>

#include <cvode/cvode.h>
#include <nvector/nvector_serial.h>
#include <sundials/sundials_dense.h>
#include <sunlinsol/sunlinsol_dense.h>
#include <sunmatrix/sunmatrix_dense.h>

#include "mechanism.H"
#include "cvode_kernels.H"

using V = pele_simd::native;
constexpr int W = V::size();
constexpr int NS = NUM_SPECIES;
constexpr int NV = NS + 1;
constexpr int NJ = NV * NV;

using clk = std::chrono::steady_clock;
static double
sec(clk::time_point a, clk::time_point b)
{
  return std::chrono::duration<double>(b - a).count();
}

struct Timers
{
  double rhs = 0, jac = 0, lu = 0, solve = 0;
};

struct Data
{
  int w = 1;          // cells per solve
  bool simd = false;  // chemistry on packs of W cells
  const double* rhoe; // the solve's cells' rho e
  Timers t;
};

// ---------------------------------------------------------------- right-hand
// side
static void
rhs_cell(const double* rhoY, double Tg, double rhoe, double* ydot, double& Tdot)
{
  double rho = 0.0, y[NS];
  for (int k = 0; k < NS; ++k)
    rho += rhoY[k];
  const double rho_inv = 1.0 / rho;
  for (int k = 0; k < NS; ++k)
    y[k] = rhoY[k] * rho_inv;
  double T = Tg, ei[NS], cv, c[NS], wdot[NS];
  int ierr = 0;
  GET_T_GIVEN_EY(rhoe * rho_inv, y, T, ierr);
  CKUMS(T, ei);
  CKCVBS(T, y, cv);
  CKYTCR(rho, T, y, c);
  CKWC(T, c, wdot);
  double rhoesrc = 0.0;
  for (int k = 0; k < NS; ++k) {
    ydot[k] = wdot[k] * mw(k);
    rhoesrc -= ydot[k] * ei[k];
  }
  Tdot = rhoesrc * (rho_inv / cv);
}

static int
f(sunrealtype, N_Vector yv, N_Vector ydv, void* ud)
{
  auto* d = static_cast<Data*>(ud);
  const auto t0 = clk::now();
  const double* y = N_VGetArrayPointer(yv);
  double* yd = N_VGetArrayPointer(ydv);
  const int w = d->w;
  if (d->simd) {
    for (int p = 0; p < w; p += W) {
      V ry[NS], ydot[NS], Tdot;
      for (int k = 0; k < NS; ++k)
        ry[k].copy_from(y + k * w + p, pele_simd::stdx::element_aligned);
      V Tg(y + NS * w + p, pele_simd::stdx::element_aligned);
      V rhoe(d->rhoe + p, pele_simd::stdx::element_aligned);
      pele_simd::rhs_e<V>(ry, Tg, rhoe, ydot, Tdot);
      for (int k = 0; k < NS; ++k)
        ydot[k].copy_to(yd + k * w + p, pele_simd::stdx::element_aligned);
      Tdot.copy_to(yd + NS * w + p, pele_simd::stdx::element_aligned);
    }
  } else {
    for (int l = 0; l < w; ++l) {
      double ry[NS], ydot[NS], Tdot;
      for (int k = 0; k < NS; ++k)
        ry[k] = y[k * w + l];
      rhs_cell(ry, y[NS * w + l], d->rhoe[l], ydot, Tdot);
      for (int k = 0; k < NS; ++k)
        yd[k * w + l] = ydot[k];
      yd[NS * w + l] = Tdot;
    }
  }
  d->t.rhs += sec(t0, clk::now());
  return 0;
}

// ---------------------------------------------------------------- Jacobian
// cJac's change of variables: RTY2JAC's Jacobian (concentrations) to rho Y
template <typename Set>
static void
scale_into(const double* Jt, Set set)
{
  for (int i = 0; i < NS; i++) {
    for (int k = 0; k < NS; k++)
      set(k, i, Jt[i * NV + k] * mw(k) * imw(i));
    set(NS, i, Jt[i * NV + NS] * imw(i));
  }
  for (int i = 0; i < NS; i++)
    set(i, NS, Jt[NS * NV + i] * mw(i));
  set(NS, NS, Jt[NS * NV + NS]);
}

static void
jac_cell(const double* y, int stride, int l, double* Jt)
{
  double rho = 0.0, Y[NS];
  for (int k = 0; k < NS; ++k)
    rho += y[k * stride + l];
  for (int k = 0; k < NS; ++k)
    Y[k] = y[k * stride + l] / rho;
  double T = y[NS * stride + l];
  const int consP = 0;
  CKYTCR(rho, T, Y, Jt); // c in Jt[0..NS)
  double c[NS];
  std::copy(Jt, Jt + NS, c);
  DWDOT(Jt, c, &T, &consP);
}

// One-cell dense SUNMatrix (production)
static int
jac_dense(
  sunrealtype,
  N_Vector yv,
  N_Vector,
  SUNMatrix J,
  void* ud,
  N_Vector,
  N_Vector,
  N_Vector)
{
  auto* d = static_cast<Data*>(ud);
  const auto t0 = clk::now();
  double Jt[NJ];
  jac_cell(N_VGetArrayPointer(yv), 1, 0, Jt);
  scale_into(Jt, [&](int row, int col, double v) {
    SM_COLUMN_D(J, col)[row] = v;
  });
  d->t.jac += sec(t0, clk::now());
  return 0;
}

// Block-diagonal matrix: w column-major NV x NV blocks
struct Block
{
  int w;
  std::vector<double> a;
  std::vector<double*> cols;
  std::vector<sunindextype> piv;
  explicit Block(int w_)
    : w(w_), a(size_t(w_) * NJ), cols(size_t(w_) * NV), piv(size_t(w_) * NV)
  {
    for (int c = 0; c < w * NV; ++c)
      cols[c] = a.data() + size_t(c) * NV;
  }
  double* block(int l) { return a.data() + size_t(l) * NJ; }
};
static Block*
B(SUNMatrix A)
{
  return static_cast<Block*>(A->content);
}

static SUNMatrix block_matrix(int w, SUNContext ctx);
static SUNMatrix_ID
block_id(SUNMatrix)
{
  return SUNMATRIX_CUSTOM;
}
static SUNMatrix
block_clone(SUNMatrix A)
{
  return block_matrix(B(A)->w, A->sunctx);
}
static void
block_destroy(SUNMatrix A)
{
  delete B(A);
  SUNMatFreeEmpty(A);
}
static SUNErrCode
block_zero(SUNMatrix A)
{
  std::fill(B(A)->a.begin(), B(A)->a.end(), 0.0);
  return SUN_SUCCESS;
}
static SUNErrCode
block_copy(SUNMatrix A, SUNMatrix C)
{
  B(C)->a = B(A)->a;
  return SUN_SUCCESS;
}
static SUNErrCode
block_scaleaddi(sunrealtype c, SUNMatrix A)
{
  Block* b = B(A);
  for (auto& v : b->a)
    v *= c;
  for (int l = 0; l < b->w; ++l)
    for (int i = 0; i < NV; ++i)
      b->block(l)[i * NV + i] += 1.0;
  return SUN_SUCCESS;
}
static SUNMatrix
block_matrix(int w, SUNContext ctx)
{
  SUNMatrix A = SUNMatNewEmpty(ctx);
  A->content = new Block(w);
  A->ops->getid = block_id;
  A->ops->clone = block_clone;
  A->ops->destroy = block_destroy;
  A->ops->zero = block_zero;
  A->ops->copy = block_copy;
  A->ops->scaleaddi = block_scaleaddi;
  return A;
}

static int
jac_block(
  sunrealtype,
  N_Vector yv,
  N_Vector,
  SUNMatrix J,
  void* ud,
  N_Vector,
  N_Vector,
  N_Vector)
{
  auto* d = static_cast<Data*>(ud);
  const auto t0 = clk::now();
  const double* y = N_VGetArrayPointer(yv);
  Block* b = B(J);
  const int w = d->w;
  if (d->simd) {
    static thread_local std::vector<V> Jp(NJ);
    alignas(64) double lane[W];
    for (int p = 0; p < w; p += W) {
      V ry[NS], rho = 0.0, Y[NS];
      for (int k = 0; k < NS; ++k) {
        ry[k].copy_from(y + k * w + p, pele_simd::stdx::element_aligned);
        rho += ry[k];
      }
      for (int k = 0; k < NS; ++k)
        Y[k] = ry[k] / rho;
      V T(y + NS * w + p, pele_simd::stdx::element_aligned);
      pele_simd::jac<V>(rho, T, Y, Jp.data(), 0);
      // scale per element, then scatter the pack's lanes to their blocks
      auto put = [&](int row, int col, const V& v) {
        v.copy_to(lane, pele_simd::stdx::vector_aligned);
        for (int l = 0; l < W; ++l)
          b->block(p + l)[col * NV + row] = lane[l];
      };
      for (int i = 0; i < NS; i++) {
        for (int k = 0; k < NS; k++)
          put(k, i, Jp[i * NV + k] * (mw(k) * imw(i)));
        put(NS, i, Jp[i * NV + NS] * imw(i));
      }
      for (int i = 0; i < NS; i++)
        put(i, NS, Jp[NS * NV + i] * mw(i));
      put(NS, NS, Jp[NS * NV + NS]);
    }
  } else {
    double Jt[NJ];
    for (int l = 0; l < w; ++l) {
      jac_cell(y, w, l, Jt);
      double* blk = b->block(l);
      scale_into(
        Jt, [&](int row, int col, double v) { blk[col * NV + row] = v; });
    }
  }
  d->t.jac += sec(t0, clk::now());
  return 0;
}

// Block-diagonal direct linear solver
struct BlockLS
{
  Data* d;
  std::vector<double> x;
};
static SUNLinearSolver_Type
bls_type(SUNLinearSolver)
{
  return SUNLINEARSOLVER_DIRECT;
}
static SUNLinearSolver_ID
bls_id(SUNLinearSolver)
{
  return SUNLINEARSOLVER_CUSTOM;
}
static SUNErrCode
bls_init(SUNLinearSolver)
{
  return SUN_SUCCESS;
}
static int
bls_setup(SUNLinearSolver S, SUNMatrix A)
{
  auto* s = static_cast<BlockLS*>(S->content);
  const auto t0 = clk::now();
  Block* b = B(A);
  int fail = 0;
  for (int l = 0; l < b->w && !fail; ++l)
    fail = SUNDlsMat_denseGETRF(
             b->cols.data() + size_t(l) * NV, NV, NV,
             b->piv.data() + size_t(l) * NV) != 0;
  s->d->t.lu += sec(t0, clk::now());
  return fail ? SUNLS_LUFACT_FAIL : SUN_SUCCESS;
}
static int
bls_solve(SUNLinearSolver S, SUNMatrix A, N_Vector xv, N_Vector bv, sunrealtype)
{
  auto* s = static_cast<BlockLS*>(S->content);
  const auto t0 = clk::now();
  Block* b = B(A);
  const int w = b->w;
  const double* rhs = N_VGetArrayPointer(bv);
  double* x = N_VGetArrayPointer(xv);
  double v[NV];
  for (int l = 0; l < w; ++l) {
    for (int k = 0; k < NV; ++k)
      v[k] = rhs[k * w + l];
    SUNDlsMat_denseGETRS(
      b->cols.data() + size_t(l) * NV, NV, b->piv.data() + size_t(l) * NV, v);
    for (int k = 0; k < NV; ++k)
      x[k * w + l] = v[k];
  }
  s->d->t.solve += sec(t0, clk::now());
  return SUN_SUCCESS;
}
static SUNErrCode
bls_free(SUNLinearSolver S)
{
  delete static_cast<BlockLS*>(S->content);
  SUNLinSolFreeEmpty(S);
  return SUN_SUCCESS;
}
static SUNLinearSolver
block_ls(Data* d, SUNContext ctx)
{
  SUNLinearSolver S = SUNLinSolNewEmpty(ctx);
  S->content = new BlockLS{d, {}};
  S->ops->gettype = bls_type;
  S->ops->getid = bls_id;
  S->ops->initialize = bls_init;
  S->ops->setup = bls_setup;
  S->ops->solve = bls_solve;
  S->ops->free = bls_free;
  return S;
}

// Packed block-diagonal matrix for SIMD packs: element (row, col) of the
// blocks of pack p's W cells is the pack a[p * NJ + col * NV + row]. LU
// without pivoting, on all lanes at once (as the GPU custom_direct solver,
// which does not pivot either); inv holds the reciprocal pivots.
struct Packed
{
  int w;
  std::vector<V> a, inv;
  explicit Packed(int w_)
    : w(w_), a(size_t(w_ / W) * NJ), inv(size_t(w_ / W) * NV)
  {
  }
};
static Packed*
P(SUNMatrix A)
{
  return static_cast<Packed*>(A->content);
}
static SUNMatrix packed_matrix(int w, SUNContext ctx);
static SUNMatrix
packed_clone(SUNMatrix A)
{
  return packed_matrix(P(A)->w, A->sunctx);
}
static void
packed_destroy(SUNMatrix A)
{
  delete P(A);
  SUNMatFreeEmpty(A);
}
static SUNErrCode
packed_zero(SUNMatrix A)
{
  std::fill(P(A)->a.begin(), P(A)->a.end(), V(0.0));
  return SUN_SUCCESS;
}
static SUNErrCode
packed_copy(SUNMatrix A, SUNMatrix C)
{
  P(C)->a = P(A)->a;
  return SUN_SUCCESS;
}
static SUNErrCode
packed_scaleaddi(sunrealtype c, SUNMatrix A)
{
  Packed* b = P(A);
  for (auto& v : b->a)
    v *= c;
  for (size_t p = 0; p < b->a.size() / NJ; ++p)
    for (int i = 0; i < NV; ++i)
      b->a[p * NJ + i * NV + i] += 1.0;
  return SUN_SUCCESS;
}
static SUNMatrix
packed_matrix(int w, SUNContext ctx)
{
  SUNMatrix A = SUNMatNewEmpty(ctx);
  A->content = new Packed(w);
  A->ops->getid = block_id;
  A->ops->clone = packed_clone;
  A->ops->destroy = packed_destroy;
  A->ops->zero = packed_zero;
  A->ops->copy = packed_copy;
  A->ops->scaleaddi = packed_scaleaddi;
  return A;
}

static int
jac_packed(
  sunrealtype,
  N_Vector yv,
  N_Vector,
  SUNMatrix J,
  void* ud,
  N_Vector,
  N_Vector,
  N_Vector)
{
  auto* d = static_cast<Data*>(ud);
  const auto t0 = clk::now();
  const double* y = N_VGetArrayPointer(yv);
  Packed* b = P(J);
  const int w = d->w;
  static thread_local std::vector<V> Jp(NJ);
  for (int p = 0; p < w; p += W) {
    V ry[NS], rho = 0.0, Y[NS];
    for (int k = 0; k < NS; ++k) {
      ry[k].copy_from(y + k * w + p, pele_simd::stdx::element_aligned);
      rho += ry[k];
    }
    for (int k = 0; k < NS; ++k)
      Y[k] = ry[k] / rho;
    V T(y + NS * w + p, pele_simd::stdx::element_aligned);
    pele_simd::jac<V>(rho, T, Y, Jp.data(), 0);
    V* a = &b->a[size_t(p / W) * NJ];
    for (int i = 0; i < NS; i++) {
      for (int k = 0; k < NS; k++)
        a[i * NV + k] = Jp[i * NV + k] * (mw(k) * imw(i));
      a[i * NV + NS] = Jp[i * NV + NS] * imw(i);
    }
    for (int i = 0; i < NS; i++)
      a[NS * NV + i] = Jp[NS * NV + i] * mw(i);
    a[NS * NV + NS] = Jp[NS * NV + NS];
  }
  d->t.jac += sec(t0, clk::now());
  return 0;
}

static int
pls_setup(SUNLinearSolver S, SUNMatrix A)
{
  auto* s = static_cast<BlockLS*>(S->content);
  const auto t0 = clk::now();
  Packed* b = P(A);
  int fail = 0;
  for (size_t p = 0; p < b->a.size() / NJ && !fail; ++p) {
    V* a = &b->a[p * NJ];
    V* inv = &b->inv[p * NV];
    for (int j = 0; j < NV; ++j) {
      const V piv = a[j * NV + j];
      if (pele_simd::stdx::any_of(piv == 0.0)) {
        fail = 1;
        break;
      }
      inv[j] = 1.0 / piv;
      for (int i = j + 1; i < NV; ++i)
        a[j * NV + i] *= inv[j];
      for (int k = j + 1; k < NV; ++k) {
        const V akj = a[k * NV + j];
        for (int i = j + 1; i < NV; ++i)
          a[k * NV + i] -= a[j * NV + i] * akj;
      }
    }
  }
  s->d->t.lu += sec(t0, clk::now());
  return fail ? SUNLS_LUFACT_FAIL : SUN_SUCCESS;
}
static int
pls_solve(SUNLinearSolver S, SUNMatrix A, N_Vector xv, N_Vector bv, sunrealtype)
{
  auto* s = static_cast<BlockLS*>(S->content);
  const auto t0 = clk::now();
  Packed* b = P(A);
  const int w = b->w;
  const double* rhs = N_VGetArrayPointer(bv);
  double* x = N_VGetArrayPointer(xv);
  for (int p = 0; p < w; p += W) {
    const V* a = &b->a[size_t(p / W) * NJ];
    const V* inv = &b->inv[size_t(p / W) * NV];
    V v[NV];
    for (int k = 0; k < NV; ++k)
      v[k].copy_from(rhs + k * w + p, pele_simd::stdx::element_aligned);
    for (int j = 0; j < NV; ++j)
      for (int i = j + 1; i < NV; ++i)
        v[i] -= a[j * NV + i] * v[j];
    for (int j = NV - 1; j >= 0; --j) {
      v[j] *= inv[j];
      for (int i = 0; i < j; ++i)
        v[i] -= a[j * NV + i] * v[j];
    }
    for (int k = 0; k < NV; ++k)
      v[k].copy_to(x + k * w + p, pele_simd::stdx::element_aligned);
  }
  s->d->t.solve += sec(t0, clk::now());
  return SUN_SUCCESS;
}
static SUNLinearSolver
packed_ls(Data* d, SUNContext ctx)
{
  SUNLinearSolver S = block_ls(d, ctx);
  S->ops->setup = pls_setup;
  S->ops->solve = pls_solve;
  return S;
}

// The largest of the cells' own WRMS norms (component k of cell l at k*w+l)
static int g_w = 1;
static sunrealtype
wrms_max(N_Vector xv, N_Vector wv)
{
  const double* x = N_VGetArrayPointer(xv);
  const double* wt = N_VGetArrayPointer(wv);
  double worst = 0.0;
  for (int l = 0; l < g_w; ++l) {
    double s = 0.0;
    for (int k = 0; k < NV; ++k) {
      const double p = x[k * g_w + l] * wt[k * g_w + l];
      s += p * p;
    }
    worst = std::max(worst, s);
  }
  return std::sqrt(worst / NV);
}

// ---------------------------------------------------------------- driver
struct Cells
{
  int n;
  std::vector<double> T, rho, rhoe, Y; // Y: n x NS, per cell
};

static Cells
read_cells(const char* path, bool shuffle, bool sort)
{
  std::ifstream in(path);
  int n, ns;
  double P;
  in >> n >> ns >> P;
  if (ns != NS) {
    std::fprintf(
      stderr, "%s: %d species, the mechanism has %d\n", path, ns, NS);
    std::exit(1);
  }
  Cells c{
    n, std::vector<double>(n), std::vector<double>(n), std::vector<double>(n),
    std::vector<double>(size_t(n) * NS)};
  for (int i = 0; i < n; ++i) {
    in >> c.T[i];
    for (int k = 0; k < NS; ++k)
      in >> c.Y[size_t(i) * NS + k];
  }
  if (shuffle) {
    std::vector<int> p(n);
    std::iota(p.begin(), p.end(), 0);
    std::shuffle(p.begin(), p.end(), std::mt19937(7));
    Cells s = c;
    for (int i = 0; i < n; ++i) {
      s.T[i] = c.T[p[i]];
      std::copy_n(&c.Y[size_t(p[i]) * NS], NS, &s.Y[size_t(i) * NS]);
    }
    c = s;
  }
  if (sort) {
    std::vector<int> p(n);
    std::iota(p.begin(), p.end(), 0);
    std::stable_sort(
      p.begin(), p.end(), [&](int a, int b) { return c.T[a] < c.T[b]; });
    Cells s = c;
    for (int i = 0; i < n; ++i) {
      s.T[i] = c.T[p[i]];
      std::copy_n(&c.Y[size_t(p[i]) * NS], NS, &s.Y[size_t(i) * NS]);
    }
    c = s;
  }
  for (int i = 0; i < n; ++i) {
    CKRHOY(P, c.T[i], &c.Y[size_t(i) * NS], c.rho[i]);
    double e;
    CKUBMS(c.T[i], &c.Y[size_t(i) * NS], e);
    c.rhoe[i] = c.rho[i] * e;
  }
  return c;
}

struct Config
{
  const char* name;
  int w;
  bool simd, dense, maxnorm;
  bool packed = false;
  double rtol = 1e-6, atol = 1e-10;
  long maxsteps = 10000;
};

struct Result
{
  double seconds;
  Timers t;
  long nst = 0, nfe = 0, nje = 0, nsetups = 0, nni = 0, netf = 0, ncfn = 0,
       fails = 0;
  std::vector<double> out; // n x NV: rhoY then T, per cell
};

static Result
run(const Config& cfg, const Cells& c, double dt, SUNContext ctx)
{
  const int w = cfg.w, n = c.n;
  Data d;
  d.w = w;
  d.simd = cfg.simd;
  std::vector<double> rhoe(w);
  d.rhoe = rhoe.data();
  N_Vector y = N_VNew_Serial(sunindextype(w) * NV, ctx);
  if (cfg.maxnorm && w > 1)
    y->ops->nvwrmsnorm = wrms_max;
  g_w = w;
  void* mem = CVodeCreate(CV_BDF, ctx);
  CVodeInit(mem, f, 0.0, y);
  CVodeSetUserData(mem, &d);
  CVodeSStolerances(mem, cfg.rtol, cfg.atol);
  SUNMatrix A;
  SUNLinearSolver LS;
  if (cfg.dense) {
    A = SUNDenseMatrix(NV, NV, ctx);
    LS = SUNLinSol_Dense(y, A, ctx);
    CVodeSetLinearSolver(mem, LS, A);
    CVodeSetJacFn(mem, jac_dense);
  } else if (cfg.packed) {
    A = packed_matrix(w, ctx);
    LS = packed_ls(&d, ctx);
    CVodeSetLinearSolver(mem, LS, A);
    CVodeSetJacFn(mem, jac_packed);
  } else {
    A = block_matrix(w, ctx);
    LS = block_ls(&d, ctx);
    CVodeSetLinearSolver(mem, LS, A);
    CVodeSetJacFn(mem, jac_block);
  }
  CVodeSetMaxNonlinIters(mem, 3);
  CVodeSetMaxErrTestFails(mem, 100);
  CVodeSetMaxNumSteps(mem, cfg.maxsteps);
  CVodeSetMaxOrd(mem, cfg.maxsteps > 10000 ? 5 : 2);
  CVodeSetJacEvalFrequency(mem, 100);

  Result r;
  r.out.resize(size_t(n) * NV);
  double* yv = N_VGetArrayPointer(y);
  // the dense solver's timers for LU and solve are not separable: left at 0
  const auto t0 = clk::now();
  for (int s = 0; s < n; s += w) {
    for (int l = 0; l < w; ++l) {
      const int i = s + l;
      for (int k = 0; k < NS; ++k)
        yv[k * w + l] = c.rho[i] * c.Y[size_t(i) * NS + k];
      yv[NS * w + l] = c.T[i];
      rhoe[l] = c.rhoe[i];
    }
    CVodeReInit(mem, 0.0, y);
    double tret;
    if (CVode(mem, dt, y, &tret, CV_NORMAL) < 0)
      ++r.fails;
    long v;
    CVodeGetNumSteps(mem, &v), r.nst += v;
    CVodeGetNumRhsEvals(mem, &v), r.nfe += v;
    CVodeGetNumJacEvals(mem, &v), r.nje += v;
    CVodeGetNumLinSolvSetups(mem, &v), r.nsetups += v;
    CVodeGetNumNonlinSolvIters(mem, &v), r.nni += v;
    CVodeGetNumErrTestFails(mem, &v), r.netf += v;
    CVodeGetNumNonlinSolvConvFails(mem, &v), r.ncfn += v;
    for (int l = 0; l < w; ++l)
      for (int k = 0; k < NV; ++k)
        r.out[size_t(s + l) * NV + k] = yv[k * w + l];
  }
  r.seconds = sec(t0, clk::now());
  r.t = d.t;
  CVodeFree(&mem);
  SUNLinSolFree(LS);
  SUNMatDestroy(A);
  N_VDestroy(y);
  return r;
}

// Error against the reference: the largest over the cells of |dT| (K) and of
// max_k |dY_k|
static void
errors(
  const Result& r, const Result& ref, const Cells& c, double& eT, double& eY)
{
  eT = eY = 0.0;
  for (int i = 0; i < c.n; ++i) {
    const double* a = &r.out[size_t(i) * NV];
    const double* b = &ref.out[size_t(i) * NV];
    double rho_a = 0.0, rho_b = 0.0;
    for (int k = 0; k < NS; ++k)
      rho_a += a[k], rho_b += b[k];
    for (int k = 0; k < NS; ++k)
      eY = std::max(eY, std::abs(a[k] / rho_a - b[k] / rho_b));
    eT = std::max(eT, std::abs(a[NS] - b[NS]));
  }
}

int
main(int argc, char** argv)
{
  if (argc < 3) {
    std::fprintf(stderr, "bench_cvode states.txt dt [shuffle|sort]\n");
    return 1;
  }
  const std::string order = argc > 3 ? argv[3] : "";
  const bool shuffle = order == "shuffle" || order == "sort";
  const Cells c = read_cells(argv[1], shuffle, order == "sort");
  const double dt = std::atof(argv[2]);
  SUNContext ctx;
  SUNContext_Create(SUN_COMM_NULL, &ctx);

  std::printf(
    "%s, %d cells%s, dt %g s, SIMD width %d\n", argv[1], c.n,
    order == "sort" ? " (shuffled, sorted by T)"
    : shuffle       ? " (shuffled)"
                    : "",
    dt, W);
  Config refc{"reference", 1, false, true, false, false, 1e-10, 1e-15, 1000000};

  const Result ref = run(refc, c, dt, ctx);
  std::printf(
    "reference: rtol 1e-10, atol 1e-15, order 5; %ld failures\n", ref.fails);

  const Config configs[] = {
    {"1 cell/solve, dense", 1, false, true, false},
    {"1 cell/solve, block", 1, false, false, false},
    {"4 cells, scalar, mean", 4, false, false, false},
    {"4 cells, scalar, max", 4, false, false, true},
    {"8 cells, scalar, mean", 8, false, false, false},
    {"8 cells, scalar, max", 8, false, false, true},
    {"16 cells, scalar, max", 16, false, false, true},
    {"8 cells, SIMD, mean", W, true, false, false},
    {"8 cells, SIMD, max", W, true, false, true},
    {"16 cells, SIMD, max", 2 * W, true, false, true},
    {"8 cells, SIMD+LU, mean", W, true, false, false, true},
    {"8 cells, SIMD+LU, max", W, true, false, true, true},
    {"16 cells, SIMD+LU, max", 2 * W, true, false, true, true},
  };
  std::printf(
    "%-24s %8s %7s %6s %6s %6s %6s %5s | %6s %6s %6s %6s | %8s %8s %s\n",
    "config", "us/cell", "speedup", "steps", "RHS", "Jac", "LU", "fails",
    "RHS%", "Jac%", "LU%", "sol%", "max dT", "max dY", "");
  double base = 0.0;
  for (const auto& cfg : configs) {
    Result r = run(cfg, c, dt, ctx);
    for (int rep = 0; rep < 2; ++rep) {
      Result s = run(cfg, c, dt, ctx);
      if (s.seconds < r.seconds)
        r = std::move(s);
    }
    if (base == 0.0)
      base = r.seconds;
    const double solves = double(c.n) / cfg.w;
    double eT, eY;
    errors(r, ref, c, eT, eY);
    const double tot = r.seconds;
    std::printf(
      "%-24s %8.2f %6.2fx %6.1f %6.1f %6.2f %6.1f %5ld | %5.0f%% %5.0f%% "
      "%5.0f%% %5.0f%% | %8.1e %8.1e\n",
      cfg.name, 1e6 * r.seconds / c.n, base / r.seconds, r.nst / solves,
      r.nfe / solves, r.nje / solves, r.nsetups / solves, r.fails,
      100 * r.t.rhs / tot, 100 * r.t.jac / tot, 100 * r.t.lu / tot,
      100 * r.t.solve / tot, eT, eY);
  }
  std::printf(
    "steps, RHS, Jac, LU: per solve (every cell of a solve is evaluated each "
    "time)\n");
  SUNContext_Free(&ctx);
}
