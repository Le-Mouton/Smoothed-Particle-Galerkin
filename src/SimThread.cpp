// =============================================================================
//  SimThread.cpp — le calcul dans un fil de travail (voir SimThread.hpp)
// =============================================================================
#include "SimThread.hpp"

#include <algorithm>
#include <chrono>
#include <new>

#ifdef SPG_HAS_OPENMP
#include <omp.h>
#endif

namespace {
using Clock = std::chrono::steady_clock;
double since(Clock::time_point t0) { return std::chrono::duration<double>(Clock::now() - t0).count(); }

// Fils OpenMP du fil de travail (le réglage d'OpenMP est propre à chaque fil)
void setOmpThreads(int n) {
#ifdef SPG_HAS_OPENMP
  if (n > 0) omp_set_num_threads(n);
#else
  (void)n;
#endif
}

constexpr double kSlice = 0.03;    // durée d'une tranche de calcul sous le verrou [s]
constexpr double kSnapEvery = 0.04; // intervalle entre deux instantanés [s]
constexpr double kMeasEvery = 0.5;  // intervalle entre deux calculs des mesures [s]
} // namespace

std::mutex& computeMutex() {
  static std::mutex m;
  return m;
}

// Calculs qui attendent le verrou : un calcul qui vient de finir sa tranche
// laisse alors la main (std::mutex n'est pas équitable : sans cela, celui qui
// vient de rendre le verrou le reprend aussitôt et l'autre n'avance pas)
static std::atomic<int> waitingForLock{0};

int SimThread::ompThreads = 0;

SimThread::~SimThread() {
  cancel();
  join();
}

void SimThread::join() {
  if (th_.joinable()) th_.join();
}

void SimThread::wait() { join(); }

void SimThread::pause() { stop_ = true; }

void SimThread::cancel() { stop_ = true; }

std::string SimThread::stage() const {
  std::lock_guard<std::mutex> lk(mtx_);
  return stage_;
}

void SimThread::post(const std::string& msg) {
  std::lock_guard<std::mutex> lk(mtx_);
  msg_ = msg;
  hasMsg_ = true;
}

bool SimThread::takeMessage(std::string& msg) {
  std::lock_guard<std::mutex> lk(mtx_);
  if (!hasMsg_) return false;
  msg = msg_;
  hasMsg_ = false;
  return true;
}

bool SimThread::latest(SimSnapshot& out) {
  std::lock_guard<std::mutex> lk(mtx_);
  if (snap_.serial == out.serial) return false;
  out = snap_;
  return true;
}

// -----------------------------------------------------------------------------
// Génération : buildSolver + CaseRun, dans le fil de travail
void SimThread::generate(const CaseParams& c) {
  cancel();
  join();
  stop_ = false;
  ready_ = false;
  run.reset(); // (l'ancien CaseRun lit l'ancien cas : on le jette avant de remplacer cas)
  {
    std::lock_guard<std::mutex> lk(mtx_);
    stage_ = "demarrage";
    snap_.measures.clear(); // (mesures du cas précédent)
  }
  state_ = GENERATING;
  th_ = std::thread(&SimThread::jobGenerate, this, c);
}

void SimThread::jobGenerate(CaseParams c) {
  setOmpThreads(ompThreads);
  {
    std::lock_guard<std::mutex> lk(computeMutex());
    cas = std::move(c);
    // aucun état du calcul précédent ne reste : solveur neuf, comme « spg run »
    // (Solver n'est pas copiable : on le détruit et on le reconstruit sur place)
    solver.~Solver();
    new (&solver) Solver();
    solver.progress = [this](const char* what) {
      std::lock_guard<std::mutex> lk2(mtx_);
      stage_ = what;
      return !stop_.load();
    };
    buildSolver(cas, solver);
    solver.progress = nullptr;
    if (!solver.initCancelled) {
      run = std::make_unique<CaseRun>(cas, solver);
      ready_ = true;
    }
  }
  {
    std::lock_guard<std::mutex> lk(mtx_);
    stage_ = solver.initCancelled ? "generation annulee" : "";
  }
  stepsPerSec_ = 0;
  snapshotNow(false);
  if (afterJob) afterJob(*this);
  state_ = IDLE;
}

// -----------------------------------------------------------------------------
// Calcul : pas après pas, par tranches de ~30 ms sous le verrou des calculs
void SimThread::start(long maxSteps) {
  join();
  if (!ready_ || !run) return;
  stop_ = false;
  state_ = RUNNING;
  th_ = std::thread(&SimThread::jobRun, this, maxSteps);
}

void SimThread::jobRun(long maxSteps) {
  setOmpThreads(ompThreads);
  const auto t0 = Clock::now();
  auto lastSnap = t0, lastMeas = t0;
  long steps = 0;
  const long step0 = solver.stepCount;
  while (!stop_ && !run->done() && (maxSteps < 0 || steps < maxSteps)) {
    {
      ++waitingForLock;
      std::lock_guard<std::mutex> lk(computeMutex());
      --waitingForLock;
      applyKernelGlobals(cas); // (l'autre calcul a pu les changer entre deux tranches)
      const auto ts = Clock::now();
      while (!stop_ && !run->done() && (maxSteps < 0 || steps < maxSteps)) {
        if (beforeStep) beforeStep(*this);
        run->step();
        ++steps;
        if (cas.run.analysis != Analysis::Dynamics || since(ts) > kSlice) break;
      }
      const double el = since(t0);
      if (el > 0) stepsPerSec_ = (solver.stepCount - step0) / el;
      if (since(lastSnap) > kSnapEvery) {
        const bool meas = since(lastMeas) > kMeasEvery;
        snapshotNow(meas);
        lastSnap = Clock::now();
        if (meas) lastMeas = lastSnap;
      }
    }
    // laisse sa tranche à l'autre calcul (simulation / onglet Validation) s'il attend
    for (int k = 0; k < 200 && waitingForLock.load() > 0; ++k) std::this_thread::sleep_for(std::chrono::microseconds(100));
  }
  {
    std::lock_guard<std::mutex> lk(computeMutex());
    applyKernelGlobals(cas);
    if (afterJob) afterJob(*this);
    snapshotNow(true);
  }
  state_ = IDLE;
}

// -----------------------------------------------------------------------------
void SimThread::snapshotNow(bool withMeasures) {
  SimSnapshot s;
  const ParticleSet& p = solver.p;
  const ExplicitDynamics& d = solver.dyn;
  s.valid = ready_ && run != nullptr;
  s.n = p.size();
  s.dx = p.dx;
  if (snapshotFields && s.n > 0) {
    const int n = s.n;
    s.x = p.x;
    s.v = p.v;
    s.u.resize(n);
    s.vonMises.resize(n);
    s.bcType.resize(n);
    for (int i = 0; i < n; ++i) {
      s.u[i] = (p.x[i] - p.X0[i]).norm();
      s.vonMises[i] = vonMises(p.sigma[i]);
      s.bcType[i] = p.bcType[i];
    }
    s.epsp = p.epsp;
    s.T = p.T;
    s.epspRate = p.epspRate;
    s.damage = p.damage;
    s.contact.assign(p.contact.begin(), p.contact.end());
    s.contactEver.assign(p.contactEver.begin(), p.contactEver.end());
    if ((int)d.eps.size() == n) {
      s.strain.resize(n);
      for (int i = 0; i < n; ++i) s.strain[i] = d.principalStrain(i);
    }
  }
  s.time = solver.time;
  s.step = solver.stepCount;
  s.tFinal = cas.run.tFinal;
  if (s.valid) {
    s.dt = run->timeStep();
    s.started = run->started();
    s.done = run->done();
  }
  s.diverged = solver.diverged;
  s.divergenceMessage = solver.divergenceMessage;
  s.warnings = solver.warnings;
  s.stepsPerSec = stepsPerSec_;
  if (s.valid && solver.stepCount > 0) {
    SimStats& t = s.stats;
    t.negativeMasses = d.negativeMasses;
    t.totalMass = d.totalMass();
    t.momentum = d.linearMomentum(p).norm();
    t.Ekin = d.energy.kinetic;
    t.Estrain = d.energy.strain;
    t.Etot = d.energy.total();
    t.extWork = d.externalWork - solver.extWork0;
    t.friction = d.frictionWork;
    t.balance = solver.energyBalance();
    t.large = d.kin == Kinematics::LARGE;
    t.maxStrain = d.maxPrincipalStrain();
    t.resets = d.resets;
    t.rkDegenerate = d.rkDegenerateLast;
    t.minDetFtot = d.minDetFtot;
    t.minDetF = d.minDetF;
    t.wall = cas.bc.wall;
    t.wallContacts = d.wallContacts;
    t.bonds = d.bonds.enabled;
    t.bondsBroken = d.bondsBroken;
    t.isolated = d.isolatedParticles;
    t.conduction = d.conduction && d.kappa > 0;
    t.thermalSteps = d.thermalSteps;
    if (t.conduction) t.thermalDt = d.thermalStableStep(p);
    t.plastic = d.jc.enabled;
    t.plasticPoints = d.plasticPoints;
    for (int i = 0; i < p.size(); ++i) {
      t.Tmax = std::max(t.Tmax, p.T[i]);
      t.epspMax = std::max(t.epspMax, p.epsp[i]);
    }
  }
  {
    // outils (fiche 10) : avant le premier pas, dyn.tools est encore vide
    const std::vector<Tool>& tl = solver.dyn.tools.empty() ? solver.tools : solver.dyn.tools;
    for (const Tool& T : tl) {
      s.toolPos.push_back(T.pos);
      s.toolAngle.push_back(T.angle);
    }
  }
  if (snapshotFields) {
    s.histEkin = solver.histEkin;
    s.histEstrain = solver.histEstrain;
    s.histEtot = solver.histEtot;
    if (run) {
      s.curveHeader = run->curveHeader;
      s.curves = run->curves;
    }
  }
  if (withMeasures && s.valid && s.started) s.measures = run->measures();
  std::lock_guard<std::mutex> lk(mtx_);
  if (!withMeasures) s.measures = snap_.measures; // garde les dernières mesures
  s.serial = ++serial_;
  snap_ = std::move(s);
}
