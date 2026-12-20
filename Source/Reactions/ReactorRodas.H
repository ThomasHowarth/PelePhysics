#ifndef REACTORRODAS_H
#define REACTORRODAS_H

// ReactorRodas: the chemistry integrated by a Rosenbrock method, RODAS4
// (Hairer and Wanner, Solving Ordinary Differential Equations II, IV.7: 4th
// order, L-stable, stiffly accurate, with an embedded 3rd order solution for
// the error). Each step evaluates J and factors the system matrix once, then
// solves one linear system for each of the 6 stages: there is no Newton
// iteration, so the control flow is the same for every cell. The linear
// algebra is the custom direct solver's: J written straight in the pattern
// of its LU factors (CEPTR's JacobianLU), factored in place by SparseLU.H.
//
// The state is rho Y then T, as ReactorCvode's, but T is integrated as a
// variable, dT/dt = (the energy source - sum e_k d(rho Y_k)/dt) / (rho c_v)
// (h and c_p for the h reactor), rather than recomputed from the energy at
// each evaluation: the right-hand side does not depend on time, and J
// (with its T row and column) is its Jacobian, as Rosenbrock methods need.
// At the end, T is recomputed from the energy, as for the other reactors.
//
// On CPUs, cells are integrated in packs of the vector width (PackMath.H)
// in lockstep, each with its own step size (rodas.pack = 1: one at a time).
// On GPUs, one kernel integrates the box's cells over the whole step: each
// thread takes cells from a counter the threads share until none are left,
// with its matrix interleaved with the other threads' (coalesced), so that
// the memory is that of the threads in flight (rodas.gpu_scratch_mb), not of
// the cells.

#include "ReactorBase.H"
#include "ReactorCvodeCustomLinSolver.H"
#include "SparseLU.H"

#include <type_traits>
#include <vector>

// Packs of cells where the target has them and the mechanism computes on
// them (its QSS species' functions do not)
#if defined(PELE_HAS_PACKS) && \
  !(defined(NUM_QSSA_GAS_SPECIES) && NUM_QSSA_GAS_SPECIES > 0)
#define PELE_RODAS_PACKS
#endif

namespace pele::physics::reactions {

// The factors' numbers in single precision (rodas.precision = single): float
// for a number, and for a pack of doubles a vector of as many floats (GCC
// drops a vector_size that depends on a template parameter: one
// specialization each)
template <typename R>
struct rodas_single
{
  using type = float;
};
#ifdef PELE_RODAS_PACKS
template <>
struct rodas_single<pele::physics::pack::Pack2>
{
  typedef float type __attribute__((vector_size(8)));
};
template <>
struct rodas_single<pele::physics::pack::Pack4>
{
  typedef float type __attribute__((vector_size(16)));
};
template <>
struct rodas_single<pele::physics::pack::Pack8>
{
  typedef float type __attribute__((vector_size(32)));
};
#endif
template <typename R>
using rodas_single_t = typename rodas_single<R>::type;

// x in To's numbers: a number cast, a vector converted element by element
template <typename To, typename From>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE To
rodas_convert(const From x) noexcept
{
#ifdef PELE_RODAS_PACKS
  if constexpr (!std::is_arithmetic_v<From>) {
    return __builtin_convertvector(x, To);
  } else
#endif
  {
    return static_cast<To>(x);
  }
}

// The Rosenbrock methods, in the form of Hairer and Wanner's RODAS code:
// with W = I / (gamma h) - J, stage i solves
//   W u_i = f(y + sum_j a(i, j) u_j) + sum_j (c(i, j) / h) u_j   (j < i)
// Both are stiffly accurate: the step's solution is the last stage's
// argument plus its u; the error estimate is sum_i e(i) u_i. Coefficients are
// functions rather than arrays: device code cannot index a static constexpr
// member array at run time.

// RODAS4 (Hairer and Wanner, Solving ODEs II, IV.7): 4th order, 6 stages,
// L-stable, with a 3rd order embedded solution. J must be exact.
struct Rodas4
{
  static constexpr int stages = 6;
  static constexpr amrex::Real gamma = 0.25;
  static constexpr bool w_method = false;
  AMREX_GPU_HOST_DEVICE static constexpr amrex::Real
  a(const int i, const int j) noexcept
  {
    constexpr amrex::Real t[stages][stages - 1] = {
      {},
      {1.544},
      {0.9466785280815826, 0.2557011698983284},
      {3.314825187068521, 2.896124015972201, 0.9986419139977817},
      {1.221224509226641, 6.019134481288629, 12.53708332932087,
       -0.6878860361058950},
      {1.221224509226641, 6.019134481288629, 12.53708332932087,
       -0.6878860361058950, 1.0}};
    return t[i][j];
  }
  AMREX_GPU_HOST_DEVICE static constexpr amrex::Real
  c(const int i, const int j) noexcept
  {
    constexpr amrex::Real t[stages][stages - 1] = {
      {},
      {-5.6688},
      {-2.430093356833875, -0.2063599157091915},
      {-0.1073529058151375, -9.594562251023355, -20.47028614809616},
      {7.496443313967647, -10.24680431464352, -33.99990352819905,
       11.70890893206160},
      {8.083246795921522, -7.981132988064893, -31.52159432874371,
       16.31930543123136, -6.058818238834054}};
    return t[i][j];
  }
  // the error: u_6 alone
  AMREX_GPU_HOST_DEVICE static constexpr amrex::Real e(const int i) noexcept
  {
    return i == stages - 1 ? 1.0 : 0.0;
  }
  // the order of the embedded solution, plus one: the step size
  // controller's exponent is -1/err_order
  static constexpr amrex::Real err_order = 4.0;
};

// Rodas4P (Steinebach 1995): RODAS4's form (order 4, 6 stages, L-stable,
// stiffly accurate, the error u_6 of order 3), with the order conditions
// that keep its order on very stiff (parabolic) problems; J must be exact.
// Coefficients as OrdinaryDiffEq.jl's (RODAS4PA, RODAS4PC), checked here:
// orders 4 and 3, and Robertson's problem.
struct Rodas4p
{
  static constexpr int stages = 6;
  static constexpr amrex::Real gamma = 0.25;
  static constexpr bool w_method = false;
  AMREX_GPU_HOST_DEVICE static constexpr amrex::Real
  a(const int i, const int j) noexcept
  {
    constexpr amrex::Real t[stages][stages - 1] = {
      {},
      {3.0},
      {1.831036793486759, 0.4955183967433795},
      {2.304376582692669, -0.05249275245743001, -1.176798761832782},
      {-7.170454962423024, -4.741636671481785, -16.31002631330971,
       -1.062004044111401},
      {-7.170454962423024, -4.741636671481785, -16.31002631330971,
       -1.062004044111401, 1.0}};
    return t[i][j];
  }
  AMREX_GPU_HOST_DEVICE static constexpr amrex::Real
  c(const int i, const int j) noexcept
  {
    constexpr amrex::Real t[stages][stages - 1] = {
      {},
      {-12.0},
      {-8.791795173947035, -2.207865586973518},
      {10.81793056857153, 6.780270611428266, 19.5348594464241},
      {34.19095006749676, 15.49671153725963, 54.7476087596413,
       14.16005392148534},
      {34.62605830930532, 15.30084976114473, 56.99955578662667,
       18.40807009793095, -5.714285714285717}};
    return t[i][j];
  }
  // the error: u_6 alone
  AMREX_GPU_HOST_DEVICE static constexpr amrex::Real e(const int i) noexcept
  {
    return i == stages - 1 ? 1.0 : 0.0;
  }
  static constexpr amrex::Real err_order = 4.0;
};

// Rodas4P2 (Steinebach, Progress in Differential-Algebraic Equations II,
// 2020): Rodas4P improved, with more of those conditions met; it also keeps
// order 2 with an approximate J or one kept between steps (RODAS4 and
// Rodas4P fall to 1), so that it may take them (rodas.jacobian = precond,
// rodas.jac_reuse). As Rodas4P otherwise; coefficients as OrdinaryDiffEq.jl's
// (RODAS4P2A, RODAS4P2C), checked in the same way.
struct Rodas4p2
{
  static constexpr int stages = 6;
  static constexpr amrex::Real gamma = 0.25;
  static constexpr bool w_method = false;
  AMREX_GPU_HOST_DEVICE static constexpr amrex::Real
  a(const int i, const int j) noexcept
  {
    constexpr amrex::Real t[stages][stages - 1] = {
      {},
      {3.0},
      {0.906377755268814, -0.189707390391685},
      {3.758617027739064, 1.161741776019525, -0.849258085312803},
      {7.089566927282776, 4.573591406461604, -8.423496976860259,
       -0.959280113459775},
      {7.089566927282776, 4.573591406461604, -8.423496976860259,
       -0.959280113459775, 1.0}};
    return t[i][j];
  }
  AMREX_GPU_HOST_DEVICE static constexpr amrex::Real
  c(const int i, const int j) noexcept
  {
    constexpr amrex::Real t[stages][stages - 1] = {
      {},
      {-12.0},
      {-6.354581592719008, 0.338972550544623},
      {-8.575016317114033, -7.606483992117508, 12.22499765012482},
      {-5.888975457523102, -8.15739661784182, 24.805546872612922,
       12.79040151279698},
      {-4.408651676063871, -6.692003137674639, 24.625568527593117,
       16.627521966636085, -5.714285714285718}};
    return t[i][j];
  }
  // the error: u_6 alone
  AMREX_GPU_HOST_DEVICE static constexpr amrex::Real e(const int i) noexcept
  {
    return i == stages - 1 ? 1.0 : 0.0;
  }
  static constexpr amrex::Real err_order = 4.0;
};

// ROS34PW2 (Rang and Angermann, BIT 45, 2005): 3rd order, 4 stages,
// L-stable, with a 2nd order embedded solution; a W-method, whose order holds
// with any matrix in place of J (an approximation, or one kept from an
// earlier step). Its coefficients converted to the form above from theirs
// (alpha, gamma, b, bhat): a = alpha Gamma^-1, c = diag(1/gamma) - Gamma^-1,
// e = (b - bhat) Gamma^-1.
struct Ros34pw2
{
  static constexpr int stages = 4;
  static constexpr amrex::Real gamma = 0.4358665215084590;
  static constexpr bool w_method = true;
  AMREX_GPU_HOST_DEVICE static constexpr amrex::Real
  a(const int i, const int j) noexcept
  {
    constexpr amrex::Real t[stages][stages - 1] = {
      {},
      {2.0},
      {1.4192173174557652, -0.2592322116729697},
      {4.184760482319161, -0.285192017355496, 2.2942803602790423}};
    return t[i][j];
  }
  AMREX_GPU_HOST_DEVICE static constexpr amrex::Real
  c(const int i, const int j) noexcept
  {
    constexpr amrex::Real t[stages][stages - 1] = {
      {},
      {-4.588560720558084},
      {-4.184760482319161, 0.285192017355496},
      {-6.36817920012836, -6.795620944466837, 2.870098604331055}};
    return t[i][j];
  }
  AMREX_GPU_HOST_DEVICE static constexpr amrex::Real e(const int i) noexcept
  {
    constexpr amrex::Real t[stages] = {
      0.27774994764796945, -1.4032398951759986, 1.7726301276675511, 0.5};
    return t[i];
  }
  static constexpr amrex::Real err_order = 3.0;
};

// Rodas5P (Steinebach, BIT 63, 2023): 5th order, 8 stages, L-stable,
// stiffly accurate, with a 4th order embedded solution, the error u_8; J
// must be exact. Coefficients as OrdinaryDiffEq.jl's (RODAS5PA, RODAS5PC),
// in this form already; checked here: orders 5 and 4, and Robertson's
// problem.
struct Rodas5p
{
  static constexpr int stages = 8;
  static constexpr amrex::Real gamma = 0.21193756319429014;
  static constexpr bool w_method = false;
  AMREX_GPU_HOST_DEVICE static constexpr amrex::Real
  a(const int i, const int j) noexcept
  {
    constexpr amrex::Real r6[stages - 1] = {
      -7.502846399306121, 2.561846144803919, -11.627539656261098,
      -0.18268767659942256, 0.030198172008377946};
    constexpr amrex::Real t[stages][stages - 1] = {
      {},
      {3.0},
      {2.849394379747939, 0.45842242204463923},
      {-6.954028509809101, 2.489845061869568, -10.358996098473584},
      {2.8029986275628964, 0.5072464736228206, -0.3988312541770524,
       -0.04721187230404641},
      {r6[0], r6[1], r6[2], r6[3], r6[4]},
      {r6[0], r6[1], r6[2], r6[3], r6[4], 1.0},
      {r6[0], r6[1], r6[2], r6[3], r6[4], 1.0, 1.0}};
    return t[i][j];
  }
  AMREX_GPU_HOST_DEVICE static constexpr amrex::Real
  c(const int i, const int j) noexcept
  {
    constexpr amrex::Real t[stages][stages - 1] = {
      {},
      {-14.155112264123755},
      {-17.97296035885952, -2.859693295451294},
      {147.12150275711716, -1.41221402718213, 71.68940251302358},
      {165.43517024871676, -0.4592823456491126, 42.90938336958603,
       -5.961986721573306},
      {24.854864614690072, -3.0009227002832186, 47.4931110020768,
       5.5814197821558125, -0.6610691825249471},
      {30.91273214028599, -3.1208243349937974, 77.79954646070892,
       34.28646028294783, -19.097331116725623, -28.087943162872662},
      {37.80277123390563, -3.2571969029072276, 112.26918849496327,
       66.9347231244047, -40.06618937091002, -54.66780262877968,
       -9.48861652309627}};
    return t[i][j];
  }
  AMREX_GPU_HOST_DEVICE static constexpr amrex::Real e(const int i) noexcept
  {
    return i == stages - 1 ? 1.0 : 0.0;
  }
  static constexpr amrex::Real err_order = 5.0;
};

// Rodas6P (Steinebach, arXiv:2511.21252, 2025): order 6, L-stable, stiffly
// accurate, 16 stages a step (its three more stages are for dense output,
// not used here), the error u_16 of order 5; J must be exact. Coefficients
// as OrdinaryDiffEq.jl's (RODAS6PA, RODAS6PC), checked here: orders 6 and 5.
struct Rodas6p
{
  static constexpr int stages = 16;
  static constexpr amrex::Real gamma = 0.26;
  static constexpr bool w_method = false;
  AMREX_GPU_HOST_DEVICE static constexpr amrex::Real
  a(const int i, const int j) noexcept
  {
    constexpr amrex::Real t[stages][stages - 1] = {
      {},
      {1.7111784962693573},
      {3.338661438538325, 1.7785154948506772},
      {2.936071270275081, 0.9182685464146361, 0.3700626437020361},
      {4.659498341685848, 1.750740798902701, 0.5870646872926452,
       0.8880273208834594},
      {4.0197306615530755, 2.839611966871549, -0.5985886977898102,
       0.08804800108767567, 1.5622259206803966},
      {1.988416726724047, -0.379547946940864, 0.9004347186464728,
       1.4277449221484224, -0.7433508015345144, -0.042432590368607255},
      {1.8376133238441654, 1.9114959548124457, -0.6715227349230231,
       0.2358079620635186, 3.6095202089874117, 0.8151701113738031,
       0.9206065341545108},
      {-0.766306772356088, 3.209956697664864, -3.3123779344961592,
       -3.0203200762095332, 4.800864725315542, 1.1604579105760842,
       0.4424812765132964, 0.3706918590956091},
      {6.232416226700401, 2.6089061288608786, -0.6004565639275875,
       -3.3845987889094653, 0.42397260663019737, 0.35421155529651493,
       0.30716464971632756, 1.5008969261275715, 0.5102657561692372},
      {0.023392109748070492, 1.4081998520657641, -0.7199787823918794,
       0.7361286083371824, 2.4632772861278043, 0.46923886035475726,
       0.1205787235019629, -0.8578747086506138, -0.2588726092696778,
       -0.4397748045492015},
      {2.953951852943472, -0.5094757863221286, 0.3109577019600045,
       -3.5298051247141733, -3.545755924579993, -0.33681829638738314,
       -0.5663219967973026, 1.1332773651373889, 0.15030559921640937,
       0.25755454716019555, 0.29836356640198125},
      {3.613614004197333, 0.6635854700997046, 0.021719370087612728,
       -1.4950066071478674, 0.7257768429136315, -0.05542296424699332,
       0.6617050893162496, 1.5916006835996634, 0.004468857383033254,
       0.3492741589610665, -0.20270398239783438, 0.6407744206145284},
      {0.6650675322630164, 3.8649437891996143, -3.5568168140908862,
       0.30445082364848014, 6.687033712252074, 1.7577448564663951,
       0.7252352806302017, 0.8340620415656512, 0.288756122559755,
       -0.014344518613253377, -0.9202387269679146, 0.1235675186947092,
       0.5210532009614854},
      {0.6650675322630163, 3.864943789199614, -3.5568168140908876,
       0.30445082364847914, 6.687033712252074, 1.7577448564663951,
       0.7252352806302018, 0.834062041565651, 0.2887561225597551,
       -0.014344518613253487, -0.9202387269679145, 0.12356751869470915,
       0.5210532009614851, 1.0},
      {0.6650675322630177, 3.864943789199614, -3.5568168140908876,
       0.30445082364847964, 6.687033712252074, 1.7577448564663947,
       0.7252352806302018, 0.8340620415656512, 0.2887561225597553,
       -0.014344518613253388, -0.9202387269679146, 0.12356751869470915,
       0.5210532009614847, 0.9999999999999998, 1.0}};
    return t[i][j];
  }
  AMREX_GPU_HOST_DEVICE static constexpr amrex::Real
  c(const int i, const int j) noexcept
  {
    constexpr amrex::Real t[stages][stages - 1] = {
      {},
      {-6.581455754882143},
      {-17.99898897860265, -8.573983492685619},
      {-9.381383431453385, -3.147640353879416, -1.3459246069197102},
      {-2.6265331637613007, -4.114341661049238, 2.3552716210903446,
       0.7916860595752533},
      {13.234071865054425, -6.5531726714288245, 10.73126008968739,
       7.881893740344428, -12.771533510641573},
      {2.830906994202388, 0.2604988641272497, 1.2537810312593667,
       -3.3671244579321455, -10.786563365589606, -1.9308385166591397},
      {-11.060311196714387, -1.3456656966931244, -0.7657970115506183,
       6.107723730659436, 2.2037867523584938, -0.07238767937020778,
       -0.8050462039096485},
      {-18.12844382677043, -8.753725825758918, 2.21059342699439,
       11.608007179779365, -0.05812583279366939, -0.5568300956262869,
       0.22469855334210373, -3.2370311176417705},
      {-27.976343920035056, -8.591555353546772, 0.7281452536154736,
       17.638493457476986, -5.306189757628467, -3.0476569146401444,
       -5.904770682441327, -11.929084037829442, -5.050568446376497},
      {16.354749252471326, 1.4669223994142209, 5.928484441955681,
       10.74513480723443, 10.673355125609953, 3.688805562318594,
       9.180717730517506, 10.247712646451996, 1.465303310058304,
       2.6508985881732774},
      {6.914935441832399, 5.38984958631352, 5.862037438875566,
       5.348681436005972, -7.013382408252529, -1.0246660674824237,
       -2.9837100715597376, -5.836566084094612, -1.6109549842142277,
       -1.1760399923017764, 1.9280128334739643},
      {4.198711896534994, 0.6181084056782703, 0.8167077246607498,
       -11.236495255410707, -4.824409089261172, 0.7728367826492113,
       1.3033341851336357, 3.1220057171705977, 1.917167519177393,
       0.740911936448596, 2.3884839541537675, -1.0646261824518854},
      {8.439457273665866, -12.395217711948733, 8.717809686910918,
       -22.620864451522902, -20.113605406532766, -4.689776805197894,
       1.6982447341017708, 4.543406791431926, 1.613366829028557,
       1.9707273458768597, 5.732578765805261, 1.7624664316708778,
       -5.245856774591262},
      {1.71450490512272, -13.840042084553074, 6.437347401872298,
       -39.22048912909508, -25.603335547270504, -8.064795628637777,
       -0.0416146802576695, 1.2346482358729156, 2.7009872115209252,
       0.896525973043981, 11.303609670096813, 1.7547024586563815,
       -10.02276713006834, -6.93945857648056},
      {19.61213176916848, -14.311603723508286, 12.96694128305561,
       -28.107332490598257, -27.192311861144052, -4.26577843330566,
       4.2210733410202135, 10.487402162301366, 0.8300940888935481,
       2.8025411207314455, 8.878715452726594, 1.4612348690788786,
       -9.853595041510669, -7.6808377648250294, -6.870056791600298}};
    return t[i][j];
  }
  // the error: u_16 alone
  AMREX_GPU_HOST_DEVICE static constexpr amrex::Real e(const int i) noexcept
  {
    return i == stages - 1 ? 1.0 : 0.0;
  }
  static constexpr amrex::Real err_order = 6.0;
};

// Large functions that the integrator calls a few times a step (the
// mechanism's productionRate and Jacobian within): out of line, since the
// integrator is instantiated for each method, matrix and precision (and on
// CPUs value type), and each would otherwise hold its own copy. Inlined on
// GPUs, NUIGalway's CUDA build took more than 4 hours (24 to 35 minutes
// before ReactorRodas) and HIP's ran out of the runner's memory.
// -DPELE_RODAS_FORCE_INLINE inlines them on GPUs, to compare.
#if defined(AMREX_USE_GPU) && defined(PELE_RODAS_FORCE_INLINE)
#define PELE_RODAS_CALLEE AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
#else
#define PELE_RODAS_CALLEE AMREX_GPU_HOST_DEVICE AMREX_NO_INLINE
#endif

// What one cell's integration did
struct RodasCellStats
{
  int steps = 0;       // accepted steps
  int rejects = 0;     // rejected by the error test
  int zero_pivots = 0; // attempts stopped by a zero pivot (in any lane)
  int nfe = 0;         // right-hand side evaluations
  int nje = 0;         // Jacobian evaluations (and factorisations)
  bool failed = false; // stopped before the end (too many steps, h too small)
};

// Lane w of x: x itself when R is a number
template <typename R>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
rodas_lane(const R& x, const int w) noexcept
{
  if constexpr (pele::physics::pack::is_pack<R>) {
    return x[w];
  } else {
    amrex::ignore_unused(w);
    return x;
  }
}
template <typename R>
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
rodas_set_lane(R& x, const int w, const amrex::Real v) noexcept
{
  if constexpr (pele::physics::pack::is_pack<R>) {
    x[w] = v;
  } else {
    amrex::ignore_unused(w);
    x = v;
  }
}

// The right-hand side, with T a variable of the state (see above): y and ydot
// are rho Y then T, in the reactors' (CGS) units. R is amrex::Real or a pack
// of cells. rho c_v is sum rho Y_k c_v,k, so rho itself is not needed.
template <typename R>
PELE_RODAS_CALLEE void
rodas_rhs(
  const R* AMREX_RESTRICT y,
  R* AMREX_RESTRICT ydot,
  const R* AMREX_RESTRICT rYsrc,
  const R rhoesrc,
  const int reactor_type)
{
  namespace pk = pele::physics::pack;
  // the gas constant, erg / (mol K)
  constexpr amrex::Real Ru = 8.31446261815324e+07;
  const R T = y[NUM_SPECIES];
  R c[NUM_SPECIES];
  for (int k = 0; k < NUM_SPECIES; ++k) {
    c[k] = y[k] * (imw(k) * 1.0e6); // SI concentrations
  }
  R wdot[NUM_SPECIES];
  productionRate(wdot, c, T);
  // The energies and heat capacities as the EOS has them, so that T stays
  // the one it finds from the energy (GET_T_GIVEN_EY, GET_T_GIVEN_HY):
  // outside [PELE_THERMO_TMIN, PELE_THERMO_TMAX], the energies extrapolated
  // linearly from the bound Tb, with the heat capacities at Tb
#ifdef PELE_THERMO_TMIN
  constexpr amrex::Real tlo = PELE_THERMO_TMIN;
  constexpr amrex::Real thi = PELE_THERMO_TMAX;
#else
  // a mechanism that predates them (ReactorRodas::init stops it)
  constexpr amrex::Real tlo = 0.0;
  constexpr amrex::Real thi = 1.0e30;
#endif
  R Tb = pk::select(T > thi, pk::splat<R>(thi), T);
  Tb = pk::select(Tb < tlo, pk::splat<R>(tlo), Tb);
  R e[NUM_SPECIES];   // e_k / (R Tb) (h_k for the h reactor)
  R cvr[NUM_SPECIES]; // c_v,k / R at Tb (c_p,k)
  if (reactor_type == ReactorTypes::e_reactor_type) {
    speciesInternalEnergy(e, Tb);
    cv_R(cvr, Tb);
  } else {
    speciesEnthalpy(e, Tb);
    cp_R(cvr, Tb);
  }
  const R dT = T - Tb;
  R src = rhoesrc;
  R rhocv = pk::splat<R>(0.0); // rho c_v / Ru
  for (int k = 0; k < NUM_SPECIES; ++k) {
    const R yd = wdot[k] * (1.0e-6 * mw(k)) + rYsrc[k];
    ydot[k] = yd;
    // e_k / Ru, mass units
    const R ek = (e[k] * Tb + cvr[k] * dT) * imw(k);
    src -= yd * (ek * Ru);
    rhocv += y[k] * (cvr[k] * imw(k));
  }
  ydot[NUM_SPECIES] = src / (rhocv * Ru);
}

// J of the cells of y (rho Y then T; R: a cell or a pack of them) in the
// pattern of LU's factors, entry s at A[s * stride], scaled to the reactor's
// variables (cvode::jacobian_scale). LU is the exact Jacobian's (SystemLU)
// or the approximate one's (PrecondLU, aJacobian_precond).
template <typename LU, typename R, typename Stride>
PELE_RODAS_CALLEE void
rodas_jacobian(
  const R* AMREX_RESTRICT y,
  const int consP,
  R* AMREX_RESTRICT A,
  const Stride stride)
{
  if constexpr (LU::direct) {
    R c[NUM_SPECIES]; // SI concentrations
    for (int k = 0; k < NUM_SPECIES; ++k) {
      c[k] = y[k] * (imw(k) * 1.0e6);
    }
    LU::jacobian_lu(A, c, y[NUM_SPECIES], consP, stride);
    const int* row_ptr = LU::row_ptr();
    const int* col_idx = LU::col_idx();
    for (int i = 0; i < LU::n; ++i) {
      for (int s = row_ptr[i]; s < row_ptr[i + 1]; ++s) {
        A[s * stride] *= cvode::jacobian_scale(i, col_idx[s]);
      }
    }
  } else {
    // mechanisms that do not write J in the factors' pattern (init stops
    // ReactorRodas)
    amrex::ignore_unused(y, consP, A, stride);
  }
}

// The data of one cell for rodas_integrate: its state (rho Y then T), and its
// sources, constant over dt
struct RodasCell
{
  amrex::Real y[NUM_SPECIES + 1];
  amrex::Real rYsrc[NUM_SPECIES];
  amrex::Real rhoesrc;
};

// How fast a cell's state moves, relative to the tolerances: the weighted
// RMS norm of f(y) (Hairer and Wanner's d1, whose inverse sets the first
// step). The cells that move fastest take the most steps; the queue takes
// them first (rodas.order_cells, on GPUs by default), so that a warp's
// threads finish together and the cheap cells fill the end.
AMREX_GPU_HOST_DEVICE inline amrex::Real
rodas_activity(
  const RodasCell& d,
  const amrex::Real rtol,
  const amrex::Real atol,
  const int reactor_type)
{
  constexpr int n = NUM_SPECIES + 1;
  amrex::Real f[n];
  rodas_rhs<amrex::Real>(d.y, f, d.rYsrc, d.rhoesrc, reactor_type);
  amrex::Real s = 0.0;
  for (int i = 0; i < n; ++i) {
    const amrex::Real q = f[i] / (rtol * std::abs(d.y[i]) + atol);
    s += q * q;
  }
  return std::sqrt(s / n);
}

// Integrate cells over dt, lanes<R> at a time in lockstep (one at a time
// when R is a number: on GPUs, each thread runs this). next() gives the
// next cell to integrate, or -1 when there are none left (on GPUs, from a
// counter that the threads share); load(c, cell) fills cell c's data;
// store(c, y, stats) takes its result. Each lane has its own step size and
// accepts or rejects its own steps; a lane whose cell is done takes the
// next. When none is left, it integrates its last cell again, discarded, so
// that every lane's arithmetic stays valid. A is scratch for the system
// matrix: LU::nnz values of F, entry s at A[s * stride] (on GPUs, the
// threads' interleaved); Jk keeps J, in R. F is R, or R in single precision
// (rodas_single_t): W is then factored in floats and each solve refined
// refine times, the residual of W = I / (gamma h) - J taken in R with J
// from Jk, which converges to the solution with W in R (so RODAS4, which
// needs W exact, keeps its order).
//
// Errors are measured as CVODE's: the weighted RMS norm, weights 1 / (rtol
// |y_i| + atol), with |y_i| the larger of the step's start and end values
// (Hairer and Wanner's choice).
template <
  typename Method,
  typename LU,
  typename R,
  typename F,
  typename Next,
  typename Load,
  typename Store,
  typename Stride = SparseLUContiguous>
AMREX_GPU_HOST_DEVICE void
rodas_integrate(
  const Next& next,
  const Load& load,
  const Store& store,
  const amrex::Real dt,
  const int reactor_type,
  const amrex::Real rtol,
  const amrex::Real atol,
  const int max_steps,
  const int jac_reuse,
  const int refine,
  const bool pi_control,
  F* AMREX_RESTRICT A,
  R* AMREX_RESTRICT Jk,
  const Stride stride = Stride{})
{
  namespace pk = pele::physics::pack;
  using M = Method;
  constexpr int n = LU::n;
  constexpr int W = pk::is_pack<R> ? pk::lanes<R>::value : 1;
  const int consP =
    static_cast<int>(reactor_type == ReactorTypes::h_reactor_type);
  const int* diag = LU::diag();

  R y[n];
  R f0[n]; // f at the step's start: the first stage's
  R u[M::stages][n];
  R yi[n]; // a stage's argument
  R ynew[n];
  R rYsrc[NUM_SPECIES];
  R rhoesrc;

  // per lane
  int cell[W];            // the cell it integrates
  bool live[W];           // whether its result is wanted
  bool fresh[W];          // whether its cell was just loaded
  bool rejected[W];       // whether its last attempt was rejected
  amrex::Real t[W];       // time reached
  amrex::Real h[W];       // next step size
  amrex::Real h_acc[W];   // the last accepted step (the PI controller's)
  amrex::Real err_acc[W]; // and its error (0: none yet)
  RodasCellStats stats[W];

  // J, kept in Jk: evaluated again only once a lane's state has moved (a
  // step accepted) and it has served jac_reuse attempts (1 but for
  // W-methods), or a lane has taken another cell. After a rejection or a zero
  // pivot, with the states where they were, only W is factored again, for
  // the new h; unless J came from older states (reused), then J is too.
  bool jac_new = true; // J must be evaluated
  bool moved = false;  // a lane's state has moved since J was
  int jac_age = 0;     // the attempts J has served

  const auto load_lane = [&](const int w, const int c) {
    jac_new = true;
    RodasCell d;
    load(c, d);
    for (int i = 0; i < n; ++i) {
      rodas_set_lane(y[i], w, d.y[i]);
    }
    for (int k = 0; k < NUM_SPECIES; ++k) {
      rodas_set_lane(rYsrc[k], w, d.rYsrc[k]);
    }
    rodas_set_lane(rhoesrc, w, d.rhoesrc);
    t[w] = 0.0;
    rejected[w] = false;
    fresh[w] = true;
    h_acc[w] = 0.0;
    err_acc[w] = 0.0;
    stats[w] = RodasCellStats{};
  };

  // The weighted RMS norm of v, lane by lane; ya and yb are the step's start
  // and end (yb nullptr: ya only)
  const auto wrms = [&](const R* v, const R* ya, const R* yb, amrex::Real* e) {
    R s = pk::splat<R>(0.0);
    for (int i = 0; i < n; ++i) {
      R ymax = pk::max(ya[i], -ya[i]);
      if (yb != nullptr) {
        ymax = pk::max(ymax, pk::max(yb[i], -yb[i]));
      }
      const R q = v[i] / (rtol * ymax + atol);
      s += q * q;
    }
    for (int w = 0; w < W; ++w) {
      e[w] = std::sqrt(rodas_lane(s, w) / n);
    }
  };

  for (int w = 0; w < W; ++w) {
    // with fewer cells than lanes, the rest integrate the first, discarded
    const int c = next();
    if (c < 0 && w == 0) {
      return;
    }
    live[w] = c >= 0;
    cell[w] = live[w] ? c : cell[0];
    load_lane(w, cell[w]);
  }
  int nlive = 0;
  for (int w = 0; w < W; ++w) {
    nlive += static_cast<int>(live[w]);
  }

  amrex::Real yl[n]; // one lane's state
  bool need_f0 = true;
  while (nlive > 0) {
    if (need_f0) {
      rodas_rhs(y, f0, rYsrc, rhoesrc, reactor_type);
      for (int w = 0; w < W; ++w) {
        ++stats[w].nfe;
      }
    }
    // First steps: a hundredth of the time over which f changes y by its
    // size (Hairer and Wanner, II.4), at most dt
    bool any_fresh = false;
    for (int w = 0; w < W; ++w) {
      any_fresh = any_fresh || fresh[w];
    }
    if (any_fresh) {
      amrex::Real d0[W];
      amrex::Real d1[W];
      wrms(y, y, nullptr, d0);
      wrms(f0, y, nullptr, d1);
      for (int w = 0; w < W; ++w) {
        if (fresh[w]) {
          h[w] = (d0[w] > 1e-5 && d1[w] > 1e-5)
                   ? amrex::min(dt, 0.01 * d0[w] / d1[w])
                   : dt;
          fresh[w] = false;
        }
      }
    }

    // This attempt's step sizes: not past dt, nor leaving a sliver
    amrex::Real hs[W];
    R inv_gh = pk::splat<R>(0.0);
    R inv_h = pk::splat<R>(0.0);
    for (int w = 0; w < W; ++w) {
      hs[w] = t[w] + 1.05 * h[w] >= dt ? dt - t[w] : h[w];
      rodas_set_lane(inv_gh, w, 1.0 / (M::gamma * hs[w]));
      rodas_set_lane(inv_h, w, 1.0 / hs[w]);
    }

    // W = I / (gamma h) - J, in the pattern of its factors, factored in
    // place, J evaluated on R (a pack: every lane at once)
    if (jac_new || (moved && jac_age >= jac_reuse)) {
      rodas_jacobian<LU>(y, consP, Jk, stride);
      for (int w = 0; w < W; ++w) {
        ++stats[w].nje;
      }
      jac_new = false;
      moved = false;
      jac_age = 0;
    }
    ++jac_age;
    for (int s = 0; s < LU::nnz; ++s) {
      A[s * stride] = rodas_convert<F>(-Jk[s * stride]);
    }
    for (int i = 0; i < n; ++i) {
      A[diag[i] * stride] += rodas_convert<F>(inv_gh);
    }
    // x = W^-1 x: with the factors, or in single precision with refinement
    const auto solve = [&](R* x) {
      if constexpr (std::is_same_v<F, R>) {
        sparse_lu_solve<LU, R>(A, x, x, stride);
      } else {
        const int* row_ptr = LU::row_ptr();
        const int* col_idx = LU::col_idx();
        R b[n];
        F xf[n];
        for (int i = 0; i < n; ++i) {
          b[i] = x[i];
          xf[i] = rodas_convert<F>(x[i]);
        }
        sparse_lu_solve<LU, F>(A, xf, xf, stride);
        for (int i = 0; i < n; ++i) {
          x[i] = rodas_convert<R>(xf[i]);
        }
        for (int it = 0; it < refine; ++it) {
          // the residual b - W x, then x += W^-1 of it
          for (int i = 0; i < n; ++i) {
            R r = b[i] - inv_gh * x[i];
            for (int s = row_ptr[i]; s < row_ptr[i + 1]; ++s) {
              r += Jk[s * stride] * x[col_idx[s]];
            }
            xf[i] = rodas_convert<F>(r);
          }
          sparse_lu_solve<LU, F>(A, xf, xf, stride);
          for (int i = 0; i < n; ++i) {
            x[i] += rodas_convert<R>(xf[i]);
          }
        }
      }
    };
    if (sparse_lu_factor<LU, F>(A, stride) != 0) {
      for (int w = 0; w < W; ++w) {
        ++stats[w].zero_pivots;
        h[w] = 0.25 * hs[w];
        rejected[w] = true;
      }
      need_f0 = false;
    } else {
      for (int i = 0; i < n; ++i) {
        u[0][i] = f0[i];
      }
      solve(u[0]);
      for (int s = 1; s < M::stages; ++s) {
        for (int i = 0; i < n; ++i) {
          R v = y[i];
          for (int j = 0; j < s; ++j) {
            v += M::a(s, j) * u[j][i];
          }
          yi[i] = v;
        }
        rodas_rhs(yi, u[s], rYsrc, rhoesrc, reactor_type);
        for (int i = 0; i < n; ++i) {
          R v = u[s][i];
          for (int j = 0; j < s; ++j) {
            v += (M::c(s, j) * inv_h) * u[j][i];
          }
          u[s][i] = v;
        }
        solve(u[s]);
      }
      for (int i = 0; i < n; ++i) {
        ynew[i] = yi[i] + u[M::stages - 1][i];
      }
      // the error estimate, in yi, which is free
      for (int i = 0; i < n; ++i) {
        R v = M::e(M::stages - 1) * u[M::stages - 1][i];
        for (int j = 0; j < M::stages - 1; ++j) {
          if (M::e(j) != 0.0) {
            v += M::e(j) * u[j][i];
          }
        }
        yi[i] = v;
      }
      amrex::Real err[W];
      wrms(yi, y, ynew, err);

      // accept or reject, lane by lane, and the next step sizes: the factor
      // 0.9 err^(-1/q), and after an accepted step, with pi_control, at most
      // Gustafsson's predictive factor, 0.9 (h / h_acc) (err_acc /
      // err^2)^(1/q), from the last accepted step's (as Hairer and Wanner's
      // RODAS); kept within [0.2, 6], and not above 1 after a rejection
      R acc = pk::splat<R>(0.0);
      bool any_acc = false;
      constexpr amrex::Real q = 1.0 / M::err_order;
      for (int w = 0; w < W; ++w) {
        stats[w].nfe += M::stages - 1;
        const bool ok = err[w] <= 1.0;
        const amrex::Real e = amrex::max<amrex::Real>(err[w], 1e-10);
        amrex::Real fac = 0.9 * std::pow(e, -q);
        if (ok && pi_control && err_acc[w] > 0.0) {
          fac = amrex::min(
            fac, 0.9 * (hs[w] / h_acc[w]) * std::pow(err_acc[w] / (e * e), q));
        }
        fac = amrex::min<amrex::Real>(6.0, amrex::max<amrex::Real>(0.2, fac));
        if (ok) {
          t[w] += hs[w];
          ++stats[w].steps;
          if (rejected[w]) {
            fac = amrex::min<amrex::Real>(fac, 1.0);
          }
          h_acc[w] = hs[w];
          err_acc[w] = amrex::max<amrex::Real>(1e-2, err[w]);
          rodas_set_lane(acc, w, 1.0);
          any_acc = true;
        } else {
          ++stats[w].rejects;
          // J from older states (reused): evaluate it where they are
          jac_new = jac_new || jac_age > 1;
        }
        rejected[w] = !ok;
        h[w] = hs[w] * fac;
      }
      for (int i = 0; i < n; ++i) {
        y[i] = pk::select(acc > 0.5, ynew[i], y[i]);
      }
      need_f0 = any_acc;
      moved = moved || any_acc;
    }

    // Lanes done (or stopped) store their cell and take the next
    for (int w = 0; w < W; ++w) {
      const bool done = t[w] >= dt;
      const bool stop =
        !done && (stats[w].steps + stats[w].rejects + stats[w].zero_pivots >=
                    max_steps ||
                  h[w] < 1e-14 * dt);
      if (!done && !stop) {
        continue;
      }
      if (live[w]) {
        stats[w].failed = stop;
        for (int i = 0; i < n; ++i) {
          yl[i] = rodas_lane(y[i], w);
        }
        store(cell[w], yl, stats[w]);
      }
      const int c = live[w] ? next() : -1;
      if (c >= 0) {
        cell[w] = c;
      } else if (live[w]) {
        live[w] = false;
        --nlive;
      }
      load_lane(w, cell[w]);
      need_f0 = true;
    }
  }
}

class ReactorRodas : public ReactorBase::Register<ReactorRodas>
{
public:
  static std::string identifier() { return "ReactorRodas"; }

  using Ordering = utils::YCOrder;

  int init(int reactor_type, int ncells) override;

  void close() override {}

  void print_final_stats(void* /*mem*/) override {}

  int react(
    const amrex::Box& box,
    amrex::Array4<amrex::Real> const& rY_in,
    amrex::Array4<amrex::Real> const& rYsrc_in,
    amrex::Array4<amrex::Real> const& T_in,
    amrex::Array4<amrex::Real> const& rEner_in,
    amrex::Array4<amrex::Real> const& rEner_src_in,
    amrex::Array4<amrex::Real> const& FC_in,
    amrex::Array4<int> const& mask,
    amrex::Real& dt_react,
    amrex::Real& time
#ifdef AMREX_USE_GPU
    ,
    amrex::gpuStream_t stream
#endif
    ) override;

  int react(
    amrex::Real* rY_in,
    amrex::Real* rYsrc_in,
    amrex::Real* rX_in,
    amrex::Real* rX_src_in,
    amrex::Real& dt_react,
    amrex::Real& time,
    int ncells
#ifdef AMREX_USE_GPU
    ,
    amrex::gpuStream_t stream
#endif
    ) override;

  void flatten(
    const amrex::Box& box,
    const int ncells,
    amrex::Array4<const amrex::Real> const& rhoY,
    amrex::Array4<const amrex::Real> const& frcExt,
    amrex::Array4<const amrex::Real> const& temperature,
    amrex::Array4<const amrex::Real> const& rhoE,
    amrex::Array4<const amrex::Real> const& frcEExt,
    amrex::Real* y_vect,
    amrex::Real* src_vect,
    amrex::Real* vect_energy,
    amrex::Real* src_vect_energy) override
  {
    flatten_ops.flatten(
      box, ncells, m_reactor_type, m_clean_init_massfrac, rhoY, frcExt,
      temperature, rhoE, frcEExt, y_vect, src_vect, vect_energy,
      src_vect_energy);
  }

  void unflatten(
    const amrex::Box& box,
    const int ncells,
    amrex::Array4<amrex::Real> const& rhoY,
    amrex::Array4<amrex::Real> const& temperature,
    amrex::Array4<amrex::Real> const& rhoE,
    amrex::Array4<amrex::Real> const& frcEExt,
    amrex::Array4<amrex::Real> const& FC_in,
    amrex::Real* y_vect,
    amrex::Real* vect_energy,
    long int* FCunt,
    amrex::Real dt) override
  {
    flatten_ops.unflatten(
      box, ncells, m_reactor_type, m_clean_init_massfrac, rhoY, temperature,
      rhoE, frcEExt, FC_in, y_vect, vect_energy, FCunt, dt);
  }

  void set_eos_parm(
    const pele::physics::eos::EosParm<pele::physics::PhysicsType::eos_type>*
      h_eosparm,
    const pele::physics::eos::EosParm<pele::physics::PhysicsType::eos_type>*
      d_eosparm) override
  {
    m_h_eosparm = h_eosparm;
    m_d_eosparm = d_eosparm;
  }

#ifdef AMREX_USE_GPU
  // Integrate ncells cells on the device (y: rho Y then T, cell by cell;
  // their sources; stats: theirs, out). Public only because a CUDA device
  // lambda's enclosing function cannot be private.
  void integrate_device(
    int ncells,
    amrex::Real* y,
    const amrex::Real* rYsrc,
    const amrex::Real* rhoesrc,
    RodasCellStats* stats,
    amrex::Real dt);

  // integrate_device for a method, a matrix and the factors' precision
  // (public as integrate_device)
  template <typename Method, typename LU, bool Single>
  void integrate_device_impl(
    int ncells,
    amrex::Real* y,
    const amrex::Real* rYsrc,
    const amrex::Real* rhoesrc,
    RodasCellStats* stats,
    amrex::Real dt);
#endif

private:
  enum class Method { rodas4, rodas4p, rodas4p2, rodas5p, rodas6p, ros34pw2 };

  // f(method, matrix, single) for the settings: the method and LU as
  // std::type_identity, single as std::bool_constant
  template <typename Fn>
  void dispatch(const Fn& f) const
  {
    const auto by_precision = [&](auto method, auto lu) {
      if (m_single) {
        f(method, lu, std::true_type{});
      } else {
        f(method, lu, std::false_type{});
      }
    };
    if (m_method == Method::rodas4) {
      by_precision(
        std::type_identity<Rodas4>{}, std::type_identity<cvode::SystemLU>{});
    } else if (m_method == Method::rodas4p) {
      by_precision(
        std::type_identity<Rodas4p>{}, std::type_identity<cvode::SystemLU>{});
    } else if (m_method == Method::rodas4p2 && m_precond) {
      by_precision(
        std::type_identity<Rodas4p2>{}, std::type_identity<cvode::PrecondLU>{});
    } else if (m_method == Method::rodas4p2) {
      by_precision(
        std::type_identity<Rodas4p2>{}, std::type_identity<cvode::SystemLU>{});
    } else if (m_method == Method::rodas5p) {
      by_precision(
        std::type_identity<Rodas5p>{}, std::type_identity<cvode::SystemLU>{});
    } else if (m_method == Method::rodas6p) {
      by_precision(
        std::type_identity<Rodas6p>{}, std::type_identity<cvode::SystemLU>{});
    } else if (m_precond) {
      by_precision(
        std::type_identity<Ros34pw2>{}, std::type_identity<cvode::PrecondLU>{});
    } else {
      by_precision(
        std::type_identity<Ros34pw2>{}, std::type_identity<cvode::SystemLU>{});
    }
  }

  // integrate for a method, a matrix and the factors' precision, the cells
  // taken in order
  template <
    typename Method,
    typename LU,
    bool Single,
    typename Load,
    typename Store>
  void integrate_impl(
    const std::vector<int>& order,
    const Load& load,
    const Store& store,
    amrex::Real dt);

#ifdef AMREX_USE_GPU
  // The statistics of the cells integrated on the device, added to the
  // totals (failures reported)
  void finish_device(
    int ncells, const RodasCellStats* d_stats, const amrex::Real* d_y);
#endif

  // Integrate ncells cells (load and store as rodas_integrate's), with the
  // pack width chosen by rodas.pack
  template <typename Load, typename Store>
  void
  integrate(int ncells, const Load& load, const Store& store, amrex::Real dt);

  // The result of one cell: its statistics added to the totals, and a
  // failure reported
  void finish_cell(amrex::Real T, const RodasCellStats& stats);

  void reset_stats();

  // The cells integrated together
  int pack_width() const;

  void print_stats() const;

  amrex::Real relTol{1e-6};
  amrex::Real absTol{1e-10};
  int m_max_steps{100000};
  bool m_abort_on_failure{true};
  // the cells integrated together: 1, or the target's packs (0)
  int m_pack{0};
  // rodas.method, rodas.jacobian (precond: aJacobian_precond's, in the
  // pattern of JacobianPrecondLU), rodas.jac_reuse (W-methods: the attempts a
  // Jacobian serves at most)
  Method m_method{Method::rodas4};
  bool m_precond{false};
  int m_jac_reuse{1};
  // rodas.precision (single: the factors in floats, each solve refined
  // rodas.refine times), rodas.order_cells (the fastest-moving cells first)
  bool m_single{false};
  int m_refine{1};
  // rodas.controller: pi (Gustafsson's predictive controller) or standard
  bool m_pi_control{true};
  // on by default on GPUs, where a warp's threads wait for its slowest; on
  // CPUs, whose lanes are refilled, it costs its right-hand sides for little
#ifdef AMREX_USE_GPU
  bool m_order_cells{true};
#else
  bool m_order_cells{false};
#endif
  // the device memory for the threads' matrices (GPUs), in MiB
  int m_gpu_scratch_mb{1024};
  utils::FlattenOps<Ordering> flatten_ops;
  int m_reactor_type{0};
  bool m_clean_init_massfrac{false};

  // Totals over the cells of one react() call (verbose > 1)
  long m_ncells{0}, m_steps{0}, m_rejects{0}, m_zero_pivots{0}, m_nfe{0},
    m_nje{0}, m_steps_max{0}, m_steps_min{0};
};
} // namespace pele::physics::reactions
#endif
