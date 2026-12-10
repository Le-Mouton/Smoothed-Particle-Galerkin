#include "CaseIO.hpp"

#include <toml++/toml.hpp>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <set>
#include <sstream>

#ifndef SPG_CASES_DIR_DEFAULT
#define SPG_CASES_DIR_DEFAULT "cases"
#endif

std::string casesDir() {
  if (const char* e = std::getenv("SPG_CASES_DIR")) return e;
  return SPG_CASES_DIR_DEFAULT;
}

namespace {

// -----------------------------------------------------------------------------
// Correspondances texte <-> valeurs
// -----------------------------------------------------------------------------
const char* kAxes[3] = {"x", "y", "z"};

struct Reader {
  std::string err;
  bool ok() const { return err.empty(); }
  void fail(const std::string& m) {
    if (err.empty()) err = m;
  }

  // Vérifie qu'une table ne contient que des clés connues
  void keys(const toml::table* t, const std::string& where, std::set<std::string> known) {
    if (!t) return;
    for (auto&& [k, v] : *t) {
      (void)v;
      if (!known.count(std::string(k.str())))
        fail("cle inconnue '" + std::string(k.str()) + "' dans [" + where + "]");
    }
  }
  void num(const toml::table* t, const char* k, double& out) {
    if (!t || !t->contains(k)) return;
    if (auto v = (*t)[k].value<double>()) out = *v;
    else fail(std::string("'") + k + "' doit etre un nombre");
  }
  void integer(const toml::table* t, const char* k, int& out) {
    if (!t || !t->contains(k)) return;
    if (auto v = (*t)[k].value<int64_t>()) out = int(*v);
    else fail(std::string("'") + k + "' doit etre un entier");
  }
  void boolean(const toml::table* t, const char* k, bool& out) {
    if (!t || !t->contains(k)) return;
    if (auto v = (*t)[k].value<bool>()) out = *v;
    else fail(std::string("'") + k + "' doit etre true ou false");
  }
  void str(const toml::table* t, const char* k, std::string& out) {
    if (!t || !t->contains(k)) return;
    if (auto v = (*t)[k].value<std::string>()) out = *v;
    else fail(std::string("'") + k + "' doit etre un texte entre guillemets");
  }
  // Vecteur : DIM composantes (3 acceptées en 2D si la dernière est nulle)
  void vec(const toml::table* t, const char* k, Vec& out) {
    if (!t || !t->contains(k)) return;
    const toml::array* a = (*t)[k].as_array();
    if (!a || (a->size() != (size_t)DIM && a->size() != 3)) {
      fail(std::string("'") + k + "' doit etre un vecteur [x, y" + (DIM == 3 ? ", z]" : "]"));
      return;
    }
    Vec v = Vec::Zero();
    for (size_t i = 0; i < a->size(); ++i) {
      auto x = (*a)[i].value<double>();
      if (!x) return fail(std::string("'") + k + "' : composante non numerique");
      if ((int)i < DIM) v[i] = *x;
      else if (*x != 0.0) return fail(std::string("'") + k + "' : composante z non nulle dans un calcul 2D");
    }
    out = v;
  }
  // Vecteur + composante selon l'axe long ("<k>_axe_long" : z en 3D, y en 2D),
  // pour qu'un même fichier serve en 2D et en 3D
  void vecLong(const toml::table* t, const std::string& k, Vec& out) {
    vec(t, k.c_str(), out);
    double l = 0.0;
    const std::string kl = k + "_axe_long";
    num(t, kl.c_str(), l);
    out[DIM - 1] += l;
  }
  // Énumération : texte parmi une liste
  template <class E>
  void choice(const toml::table* t, const char* k, E& out, std::initializer_list<std::pair<const char*, E>> list) {
    if (!t || !t->contains(k)) return;
    auto v = (*t)[k].value<std::string>();
    std::string all;
    for (auto& [name, val] : list) {
      if (v && *v == name) {
        out = val;
        return;
      }
      all += std::string(all.empty() ? "" : ", ") + name;
    }
    fail(std::string("'") + k + "' doit valoir : " + all);
  }
  // Axe : "x", "y", "z", ou "long" (dernier axe : z en 3D, y en 2D)
  void axis(const toml::table* t, const char* k, int& out, bool allowNone = false) {
    if (!t || !t->contains(k)) return;
    auto v = (*t)[k].value<std::string>();
    if (v && allowNone && *v == "aucun") {
      out = -1;
      return;
    }
    if (v && *v == "long") {
      out = DIM - 1;
      return;
    }
    for (int a = 0; a < DIM; ++a)
      if (v && *v == kAxes[a]) {
        out = a;
        return;
      }
    fail(std::string("'") + k + "' doit valoir " + (DIM == 3 ? "\"x\", \"y\", \"z\"" : "\"x\", \"y\"") + " ou \"long\"" +
         (allowNone ? " (ou \"aucun\")" : ""));
  }
};

Material materialBase(const std::string& base, bool& ok) {
  ok = true;
  if (base == "cuivre_OFHC") return cuivreOFHC();
  if (base == "aluminium_6061T6") return aluminium6061T6();
  if (base == "onde_elastique") return ondeElastique();
  ok = false;
  return Material();
}

std::string materialBaseOf(const std::string& name) {
  if (name == cuivreOFHC().name) return "cuivre_OFHC";
  if (name == aluminium6061T6().name) return "aluminium_6061T6";
  if (name == ondeElastique().name) return "onde_elastique";
  return "cuivre_OFHC";
}

// -----------------------------------------------------------------------------
// Fiche 09 : régions, fonctions du temps, CL et CI par région
// -----------------------------------------------------------------------------
// Position / vecteur géométrique : DIM composantes lues, les suivantes ignorées
// (un cas 3D relu en 2D garde x et y)
void readPoint(const toml::table* t, const char* k, Vec& out, Reader& R) {
  if (!t || !t->contains(k)) return;
  const toml::array* a = (*t)[k].as_array();
  if (!a || a->size() < (size_t)DIM || a->size() > 3) return R.fail(std::string("'") + k + "' doit etre un vecteur [x, y, z]");
  for (int i = 0; i < DIM; ++i) {
    auto x = (*a)[i].value<double>();
    if (!x) return R.fail(std::string("'") + k + "' : composante non numerique");
    out[i] = *x;
  }
}
void readNames(const toml::table* t, const char* k, std::vector<std::string>& out, Reader& R) {
  if (!t || !t->contains(k)) return;
  if (auto s = (*t)[k].value<std::string>()) {
    out.push_back(*s);
    return;
  }
  const toml::array* a = (*t)[k].as_array();
  if (!a) return R.fail(std::string("'") + k + "' doit etre un nom ou une liste de noms");
  for (size_t i = 0; i < a->size(); ++i)
    if (auto s = (*a)[i].value<std::string>()) out.push_back(*s);
    else return R.fail(std::string("'") + k + "' : chaque element doit etre un nom entre guillemets");
}
void readDoubles(const toml::table* t, const char* k, std::vector<double>& out, Reader& R) {
  if (!t || !t->contains(k)) return;
  const toml::array* a = (*t)[k].as_array();
  if (!a) return R.fail(std::string("'") + k + "' doit etre une liste de nombres");
  for (size_t i = 0; i < a->size(); ++i)
    if (auto x = (*a)[i].value<double>()) out.push_back(*x);
    else return R.fail(std::string("'") + k + "' : element non numerique");
}
template <class F> void forEachTable(const toml::table* t, const char* k, Reader& R, F f) {
  if (!t->contains(k)) return;
  const toml::array* a = (*t)[k].as_array();
  if (!a) return R.fail(std::string("conditions.") + k + " doit etre une liste [[conditions." + k + "]]");
  for (size_t i = 0; i < a->size(); ++i) {
    const toml::table* r = (*a)[i].as_table();
    if (!r) return R.fail(std::string("conditions.") + k + " : chaque element doit etre une table");
    f(r);
  }
}

void readRegions(const toml::table* t, ConditionsParams& b, Reader& R) {
  forEachTable(t, "region", R, [&](const toml::table* r) {
    R.keys(r, "conditions.region", {"nom", "forme", "min", "max", "centre", "rayon", "axe", "hauteur", "point",
                                    "normale", "seuil", "et", "ou", "sauf", "cote", "epaisseur", "epaisseur_dx"});
    Region g;
    R.str(r, "nom", g.name);
    if (g.name.empty()) R.fail("[[conditions.region]] : 'nom' manquant");
    R.choice(r, "forme", g.shape,
             {{"boite", RegionShape::Box}, {"cylindre", RegionShape::Cylinder}, {"sphere", RegionShape::Sphere},
              {"demi_espace", RegionShape::HalfSpace}, {"surface_libre", RegionShape::FreeSurface},
              {"tout", RegionShape::All}, {"tranche", RegionShape::Slab}});
    readPoint(r, "min", g.lo, R);
    readPoint(r, "max", g.hi, R);
    readPoint(r, "centre", g.center, R);
    R.num(r, "rayon", g.radius);
    R.axis(r, "axe", g.axis);
    R.num(r, "hauteur", g.height);
    readPoint(r, "point", g.point, R);
    readPoint(r, "normale", g.normal, R);
    R.num(r, "seuil", g.threshold);
    R.choice(r, "cote", g.slabSide, {{"min", 0}, {"max", 1}});
    R.num(r, "epaisseur", g.slabTol);
    double tdx = 0;
    R.num(r, "epaisseur_dx", tdx);
    if (tdx > 0) g.slabTol = -tdx; // < 0 : en nombre de dx (converti à la sélection)
    readNames(r, "ou", g.orR, R);
    readNames(r, "et", g.andR, R);
    readNames(r, "sauf", g.notR, R);
    if (g.shape == RegionShape::HalfSpace && g.normal.norm() == 0) R.fail("region " + g.name + " : normale nulle");
    for (const Region& o : b.regions)
      if (o.name == g.name) R.fail("deux regions s'appellent '" + g.name + "'");
    b.regions.push_back(g);
  });
  forEachTable(t, "fonction", R, [&](const toml::table* r) {
    R.keys(r, "conditions.fonction", {"nom", "type", "valeur", "duree", "profil", "t", "f", "amplitude", "frequence",
                                      "phase", "decalage"});
    TimeFunction f;
    R.str(r, "nom", f.name);
    if (f.name.empty()) R.fail("[[conditions.fonction]] : 'nom' manquant");
    R.choice(r, "type", f.kind,
             {{"constante", FuncKind::Constant}, {"rampe", FuncKind::Ramp}, {"table", FuncKind::Table},
              {"sinus", FuncKind::Sine}});
    R.num(r, "valeur", f.value);
    R.num(r, "duree", f.duration);
    R.choice(r, "profil", f.linear, {{"cosinus", false}, {"lineaire", true}});
    readDoubles(r, "t", f.t, R);
    readDoubles(r, "f", f.f, R);
    R.num(r, "amplitude", f.amp);
    R.num(r, "frequence", f.freq);
    R.num(r, "phase", f.phase);
    R.num(r, "decalage", f.offset);
    if (f.kind == FuncKind::Table) {
      if (f.t.empty() || f.t.size() != f.f.size()) R.fail("fonction " + f.name + " : t et f doivent avoir la meme longueur (>= 1)");
      for (size_t i = 1; i < f.t.size(); ++i)
        if (!(f.t[i] > f.t[i - 1])) R.fail("fonction " + f.name + " : les instants t doivent etre strictement croissants");
    }
    if (f.kind == FuncKind::Ramp && f.duration < 0) R.fail("fonction " + f.name + " : duree >= 0");
    b.functions.push_back(f);
  });
  forEachTable(t, "ci", R, [&](const toml::table* r) {
    R.keys(r, "conditions.ci", {"region", "vitesse", "vitesse_axe_long", "temperature", "epsp", "contrainte"});
    RegionIC ic;
    R.str(r, "region", ic.region);
    if (ic.region.empty()) R.fail("[[conditions.ci]] : 'region' manquante");
    if (r->contains("vitesse") || r->contains("vitesse_axe_long")) {
      ic.setV = true;
      R.vecLong(r, "vitesse", ic.v);
    }
    R.num(r, "temperature", ic.T);
    R.num(r, "epsp", ic.epsp);
    if (r->contains("epsp") && ic.epsp < 0) R.fail("conditions.ci : epsp doit etre >= 0");
    if (r->contains("contrainte")) {
      std::vector<double> s;
      readDoubles(r, "contrainte", s, R);
      if (s.size() != 6) R.fail("conditions.ci : contrainte = [xx, yy, zz, yz, xz, xy] (6 valeurs, Pa)");
      else {
        ic.setSigma = true;
        for (int k = 0; k < 6; ++k) ic.sigma[k] = s[k];
      }
    }
    b.regionICs.push_back(ic);
  });
}

void readRegionBC(const toml::table* r, ConditionsParams& b, Reader& R) {
  R.keys(r, "conditions.cl", {"region", "type", "composantes", "vitesse", "vitesse_axe_long", "deplacement",
                              "deplacement_axe_long", "force", "force_axe_long", "pression", "normale", "temperature",
                              "fonction"});
  RegionBC c;
  R.str(r, "region", c.region);
  R.choice(r, "type", c.kind,
           {{"encastre", RegionBCKind::Fixed}, {"vitesse", RegionBCKind::Velocity},
            {"deplacement", RegionBCKind::Displacement}, {"force", RegionBCKind::Force},
            {"pression", RegionBCKind::Pressure}, {"temperature", RegionBCKind::Temperature}});
  if (!r->contains("type")) R.fail("conditions.cl (region " + c.region + ") : 'type' manquant");
  if (r->contains("composantes")) {
    std::vector<std::string> names;
    readNames(r, "composantes", names, R);
    c.mask = 0;
    for (const std::string& s : names) {
      int a = -1;
      if (s == "long") a = DIM - 1;
      for (int d = 0; d < DIM; ++d)
        if (s == kAxes[d]) a = d;
      if (s == "z" && DIM == 2) continue; // cas 3D relu en 2D
      if (a < 0) R.fail("conditions.cl : composante inconnue '" + s + "' (x, y, z ou long)");
      else c.mask |= 1u << a;
    }
  }
  R.vecLong(r, "vitesse", c.value);
  R.vecLong(r, "deplacement", c.value);
  R.vecLong(r, "force", c.value);
  R.num(r, "pression", c.scalar);
  R.num(r, "temperature", c.scalar);
  if (r->contains("normale")) {
    c.hasNormal = true;
    readPoint(r, "normale", c.normal, R);
  }
  R.str(r, "fonction", c.func);
  b.regionBCs.push_back(c);
}

bool readTable(const toml::table& root, CaseParams& c, Reader& R) {
  c = CaseParams();
  R.keys(&root, "racine", {"id", "titre", "etape", "attendu", "dimension", "geometrie", "materiau", "methode",
                           "physique", "conditions", "simulation", "sorties", "reference", "outil"});
  R.str(&root, "id", c.id);
  R.str(&root, "titre", c.title);
  R.str(&root, "etape", c.step);
  R.str(&root, "attendu", c.expect);
  R.integer(&root, "dimension", c.dimension);
  if (c.dimension != 0 && c.dimension != DIM)
    R.fail("cas reserve au calcul " + std::to_string(c.dimension) + "D (cet executable est en " + std::to_string(DIM) +
           "D)");

  // --- géométrie ---
  if (const toml::table* g = root["geometrie"].as_table()) {
    R.keys(g, "geometrie", {"forme", "Lx", "Ly", "Lz", "rayon", "longueur", "dx", "dx_2d", "dz_axe", "grille_perturbee", "enlever"});
    R.choice(g, "forme", c.geom.shape,
             {{"boite", Shape::Box}, {"cylindre", Shape::Cylinder}, {"barre_taylor", Shape::TaylorBar}});
    R.num(g, "Lx", c.geom.Lx);
    R.num(g, "Ly", c.geom.Ly);
    R.num(g, "Lz", c.geom.Lz);
    R.num(g, "rayon", c.geom.R);
    R.num(g, "longueur", c.geom.H);
    double dx = c.geom.dx, dx2 = 0.0;
    R.num(g, "dx", dx);
    R.num(g, "dx_2d", dx2);
    setDx(c, dx, dx2);
    R.num(g, "dz_axe", c.geom.dzAxis);
    R.boolean(g, "grille_perturbee", c.geom.random);
    readNames(g, "enlever", c.removeRegions, R);
    if (c.geom.dx <= 0) R.fail("geometrie.dx doit etre > 0");
  }

  // --- matériau ---
  if (const toml::table* m = root["materiau"].as_table()) {
    R.keys(m, "materiau", {"base", "nom", "rho0", "E", "nu", "A", "B", "n", "C", "m", "eps0_point", "T_ambiante",
                           "T_fusion", "plasticite", "cp", "beta", "kappa", "eos", "eos_C0", "eos_S1", "eos_S2",
                           "eos_S3", "eos_gamma0", "eos_a"});
    std::string base = "cuivre_OFHC";
    R.str(m, "base", base);
    bool okBase;
    c.mat = materialBase(base, okBase);
    if (!okBase) R.fail("materiau.base doit valoir : cuivre_OFHC, aluminium_6061T6, onde_elastique");
    Material& M = c.mat;
    R.str(m, "nom", M.name);
    R.num(m, "rho0", M.rho0);
    R.num(m, "E", M.E);
    R.num(m, "nu", M.nu);
    R.num(m, "A", M.A);
    R.num(m, "B", M.B);
    R.num(m, "n", M.n);
    R.num(m, "C", M.C);
    R.num(m, "m", M.m);
    R.num(m, "eps0_point", M.epdot0);
    R.num(m, "T_ambiante", M.Troom);
    R.num(m, "T_fusion", M.Tmelt);
    R.boolean(m, "plasticite", M.plastic);
    R.num(m, "cp", M.cp);
    R.num(m, "beta", M.beta);
    R.num(m, "kappa", M.kappa);
    R.boolean(m, "eos", M.eosGruneisen);
    R.num(m, "eos_C0", M.eosC0);
    R.num(m, "eos_S1", M.eosS1);
    R.num(m, "eos_S2", M.eosS2);
    R.num(m, "eos_S3", M.eosS3);
    R.num(m, "eos_gamma0", M.eosGamma0);
    R.num(m, "eos_a", M.eosA);
  }

  // --- méthode ---
  if (const toml::table* t = root["methode"].as_table()) {
    MethodParams& m = c.method;
    R.keys(t, "methode", {"support_d", "support_boite", "schema", "positions", "vci", "cinematique", "smstep",
                          "dt_auto", "S", "dt_facteur", "recalcul_vitesse", "iterations_match", "mesure_vitesse",
                          "tau_filtre", "symetrie"});
    R.num(t, "support_d", m.supportFactor);
    R.boolean(t, "support_boite", m.boxSupport);
    R.choice(t, "schema", m.scheme, {{"MC-SPG", DynScheme::MCSPG}, {"DNI", DynScheme::DNI}});
    R.choice(t, "positions", m.posUpdate,
             {{"interpolees", PositionUpdate::INTERPOLATED}, {"vitesse_lissee", PositionUpdate::SMOOTHED}});
    R.boolean(t, "vci", m.useVCI);
    R.choice(t, "cinematique", m.kin, {{"grandes", Kinematics::LARGE}, {"petites", Kinematics::SMALL}});
    R.integer(t, "smstep", m.smStep);
    R.boolean(t, "dt_auto", m.autoDt);
    R.num(t, "S", m.cflS);
    R.num(t, "dt_facteur", m.dtFactor);
    R.choice(t, "recalcul_vitesse", m.resetVelocity,
             {{"MATCH", ResetVelocity::MATCH}, {"PROJECT", ResetVelocity::PROJECT}, {"KEEP", ResetVelocity::KEEP}});
    R.integer(t, "iterations_match", m.matchIterations);
    using RM = ExplicitDynamics::RateMeasure;
    R.choice(t, "mesure_vitesse", m.rateMeasure,
             {{"plastique", RM::PLASTIC}, {"totale", RM::TOTAL}, {"totale_filtree", RM::TOTAL_FILTERED}});
    R.num(t, "tau_filtre", m.rateFilterTau);
    R.boolean(t, "symetrie", m.mirrorWall);
  }

  // --- physique ---
  if (const toml::table* t = root["physique"].as_table()) {
    R.keys(t, "physique", {"rupture", "FS", "STRETCH", "conduction", "thermique_tous_les"});
    R.boolean(t, "rupture", c.physics.bondFailure);
    R.num(t, "FS", c.physics.bondFS);
    R.num(t, "STRETCH", c.physics.bondStretch);
    R.boolean(t, "conduction", c.physics.conduction);
    R.integer(t, "thermique_tous_les", c.physics.thermalEvery);
  }

  // --- conditions ---
  if (const toml::table* t = root["conditions"].as_table()) {
    ConditionsParams& b = c.bc;
    R.keys(t, "conditions", {"vitesse_initiale", "vitesse_initiale_axe_long", "v0_lineaire_axe",
                             "v0_lineaire_amplitude", "gravite", "gravite_axe_long", "mur", "outil", "cl",
                             "temperature_initiale", "temperature_cos_amplitude", "temperature_cos_axe",
                             "vitesse_angulaire", "region", "fonction", "ci"});
    readRegions(t, b, R);
    R.num(t, "vitesse_angulaire", b.omega);
    R.vecLong(t, "vitesse_initiale", b.v0);
    R.axis(t, "v0_lineaire_axe", b.v0LinearAxis, true);
    R.num(t, "v0_lineaire_amplitude", b.v0LinearAmp);
    R.vecLong(t, "gravite", b.gravity);
    R.num(t, "temperature_initiale", b.T0);
    R.num(t, "temperature_cos_amplitude", b.TcosAmp);
    R.axis(t, "temperature_cos_axe", b.TcosAxis, true);
    if (const toml::table* w = (*t)["mur"].as_table()) {
      R.keys(w, "conditions.mur", {"actif", "axe", "position", "frottement"});
      R.boolean(w, "actif", b.wall);
      R.axis(w, "axe", b.wallAxis);
      R.num(w, "position", b.wallPos);
      R.num(w, "frottement", b.wallMu);
    }
    if (const toml::table* o = (*t)["outil"].as_table()) {
      R.keys(o, "conditions.outil", {"actif", "axe", "sens", "position", "vitesse", "axe_limite", "limite_min",
                                     "profondeur", "frottement", "t_rampe"});
      RigidWall& w = b.tool;
      R.boolean(o, "actif", w.enabled);
      R.axis(o, "axe", w.axis);
      R.num(o, "sens", w.sign);
      R.num(o, "position", w.pos);
      R.num(o, "vitesse", w.vel);
      R.axis(o, "axe_limite", w.limAxis, true);
      R.num(o, "limite_min", w.limMin);
      R.num(o, "profondeur", w.depth);
      R.num(o, "frottement", w.mu);
      R.num(o, "t_rampe", w.tRamp);
    }
    if (t->contains("cl")) {
      const toml::array* a = (*t)["cl"].as_array();
      if (!a) R.fail("conditions.cl doit etre une liste [[conditions.cl]]");
      for (size_t i = 0; a && i < a->size(); ++i) {
        const toml::table* r = (*a)[i].as_table();
        if (!r) {
          R.fail("conditions.cl : chaque element doit etre une table");
          break;
        }
        if (r->contains("region")) { // fiche 09 : CL par région
          readRegionBC(r, b, R);
          continue;
        }
        R.keys(r, "conditions.cl", {"axe", "cote", "epaisseur", "epaisseur_dx", "type", "vitesse", "vitesse_axe_long",
                                                    "t_rampe"});
        BCRule rule;
        R.axis(r, "axe", rule.axis);
        R.choice(r, "cote", rule.side, {{"min", 0}, {"max", 1}});
        R.num(r, "epaisseur", rule.tol);
        R.num(r, "epaisseur_dx", rule.tolDx);
        R.choice(r, "type", rule.kind, {{"encastre", int(BC_FIXED)}, {"vitesse", int(BC_VELOCITY)}, {"libre", int(BC_FREE)}});
        R.vecLong(r, "vitesse", rule.vel);
        R.num(r, "t_rampe", rule.tRamp);
        if (rule.tRamp < 0) R.fail("conditions.cl : t_rampe doit etre >= 0");
        b.rules.push_back(rule);
      }
    }
    // noms utilisés par les CL / CI : doivent exister
    for (const RegionBC& r : b.regionBCs) {
      if (!findRegion(b.regions, r.region)) R.fail("conditions.cl : region inconnue '" + r.region + "'");
      if (!r.func.empty() && !findFunction(b.functions, r.func))
        R.fail("conditions.cl : fonction inconnue '" + r.func + "'");
    }
    for (const RegionIC& r : b.regionICs)
      if (!findRegion(b.regions, r.region)) R.fail("conditions.ci : region inconnue '" + r.region + "'");
  }

  // --- simulation, sorties ---
  if (const toml::table* t = root["simulation"].as_table()) {
    R.keys(t, "simulation", {"t_final", "thermique_seule", "analyse"});
    R.choice(t, "analyse", c.run.analysis,
             {{"dynamique", Analysis::Dynamics}, {"fonctions_forme", Analysis::ShapeFunctions},
              {"lissage", Analysis::Smoothing}, {"patch_test", Analysis::PatchTest}, {"poutre", Analysis::Beam},
              {"spectre", Analysis::Spectrum}});
    R.num(t, "t_final", c.run.tFinal);
    R.boolean(t, "thermique_seule", c.run.thermalOnly);
  }
  if (const toml::table* t = root["sorties"].as_table()) {
    R.keys(t, "sorties", {"vtk_auto", "vtk_intervalle", "mesures"});
    R.boolean(t, "vtk_auto", c.out.autoExport);
    R.num(t, "vtk_intervalle", c.out.interval);
    if (t->contains("mesures")) {
      const toml::array* a = (*t)["mesures"].as_array();
      if (!a) R.fail("sorties.mesures doit etre une liste de noms [\"Lf\", ...]");
      for (size_t i = 0; a && i < a->size(); ++i) {
        auto v = (*a)[i].value<std::string>();
        if (!v) R.fail("sorties.mesures : chaque element doit etre un nom entre guillemets");
        else c.out.measures.push_back(*v);
      }
    }
  }

  // --- outils rigides (fiche 10) : [[outil]]
  if (root.contains("outil")) {
    const toml::array* a = root["outil"].as_array();
    if (!a) R.fail("outil doit etre une liste [[outil]]");
    for (size_t i = 0; a && i < a->size(); ++i) {
      const toml::table* r = (*a)[i].as_table();
      if (!r) {
        R.fail("[[outil]] : chaque element doit etre une table");
        break;
      }
      R.keys(r, "outil", {"nom", "forme", "position", "position_axe_long", "axe", "rayon", "rayon_bord", "longueur", "rayon_interieur",
                          "rayon_exterieur", "demi_angle", "angle_coupe", "angle_depouille", "longueur_depouille",
                          "cote_copeau", "dents", "angle_initial", "vitesse", "vitesse_axe_long", "deplacement",
                          "deplacement_axe_long", "fonction", "vitesse_rotation", "fonction_rotation", "frottement",
                          "profondeur", "hauteur", "pre_trou"});
      Tool T;
      R.str(r, "nom", T.name);
      R.choice(r, "forme", T.shape,
               {{"plan", ToolShape::Plane}, {"sphere", ToolShape::Sphere}, {"cylindre", ToolShape::Cylinder},
                {"poincon", ToolShape::FlatPunch}, {"cone", ToolShape::Cone}, {"matrice", ToolShape::Die},
                {"arete", ToolShape::Edge}, {"fraise", ToolShape::Cutter}});
      R.vecLong(r, "position", T.pos0);
      // axe : vecteur, ou texte "x", "-x", "y", "-y", "z", "-z", "long", "-long"
      // ("long" : z en 3D, y en 2D ; le même fichier sert dans les deux dimensions)
      T.axis = Vec::Zero();
      T.axis[DIM - 1] = 1.0;
      if (r->contains("axe")) {
        if (auto sAx = (*r)["axe"].value<std::string>()) {
          std::string a = *sAx;
          const double sg = (!a.empty() && a[0] == '-') ? -1.0 : 1.0;
          if (!a.empty() && (a[0] == '-' || a[0] == '+')) a = a.substr(1);
          int k = a == "long" ? DIM - 1 : a == "x" ? 0 : a == "y" ? 1 : (a == "z" && DIM == 3) ? 2 : -1;
          if (k < 0) R.fail("outil " + T.name + " : axe = \"x\", \"-x\", \"y\", ..., \"long\", \"-long\" ou un vecteur");
          else T.axis = sg * Vec::Unit(k);
        } else {
          readPoint(r, "axe", T.axis, R);
        }
      }
      if (T.axis.norm() == 0) R.fail("outil " + T.name + " : axe nul");
      R.num(r, "rayon", T.radius);
      R.num(r, "rayon_bord", T.edgeRadius);
      R.num(r, "longueur", T.length);
      R.num(r, "rayon_interieur", T.innerRadius);
      R.num(r, "rayon_exterieur", T.outerRadius);
      R.num(r, "demi_angle", T.halfAngle);
      R.num(r, "angle_coupe", T.rakeAngle);
      R.num(r, "angle_depouille", T.clearanceAngle);
      R.num(r, "longueur_depouille", T.clearanceLength);
      R.num(r, "angle_initial", T.angle0);
      R.num(r, "hauteur", T.height);
      R.boolean(r, "pre_trou", T.preHole);
      if (T.height < 0) R.fail("outil " + T.name + " : hauteur >= 0");
      readPoint(r, "cote_copeau", T.chipSide, R);
      {
        double nt = T.teeth;
        R.num(r, "dents", nt);
        T.teeth = int(std::lround(nt));
        if (T.teeth < 1) R.fail("outil " + T.name + " : dents >= 1");
      }
      if (T.shape == ToolShape::Edge && T.clearanceAngle <= 0)
        R.fail("outil " + T.name + " : angle_depouille > 0 (sinon la face de depouille frotte sur la surface usinee)");
      R.vecLong(r, "vitesse", T.vel);
      if (r->contains("deplacement") || r->contains("deplacement_axe_long")) {
        T.dispMode = true;
        R.vecLong(r, "deplacement", T.disp);
      }
      R.str(r, "fonction", T.func);
      R.num(r, "vitesse_rotation", T.omega);
      R.str(r, "fonction_rotation", T.funcRot);
      R.num(r, "frottement", T.mu);
      R.num(r, "profondeur", T.depth);
      if (T.mu < 0) R.fail("outil " + T.name + " : frottement >= 0");
      for (const std::string& fn : {T.func, T.funcRot})
        if (!fn.empty() && !findFunction(c.bc.functions, fn)) R.fail("outil " + T.name + " : fonction inconnue '" + fn + "'");
      for (const Tool& o : c.tools)
        if (o.name == T.name) R.fail("deux outils s'appellent '" + T.name + "'");
      T.reset();
      c.tools.push_back(T);
    }
  }

  for (const std::string& nm : c.removeRegions)
    if (!findRegion(c.bc.regions, nm)) R.fail("geometrie.enlever : region inconnue '" + nm + "'");

  // --- références : [[reference]] mesure = "Lf", valeur = .., tolerance = .. (ou maximum / minimum)
  if (root.contains("reference")) {
    const toml::array* a = root["reference"].as_array();
    if (!a) R.fail("reference doit etre une liste [[reference]]");
    for (size_t i = 0; a && i < a->size(); ++i) {
      const toml::table* r = (*a)[i].as_table();
      if (!r) {
        R.fail("[[reference]] : chaque element doit etre une table");
        break;
      }
      R.keys(r, "reference", {"mesure", "valeur", "tolerance", "maximum", "minimum", "dimension", "source"});
      Reference ref;
      R.str(r, "mesure", ref.name);
      if (ref.name.empty()) R.fail("[[reference]] : 'mesure' manquante");
      const int forms = r->contains("valeur") + r->contains("maximum") + r->contains("minimum");
      if (forms != 1) R.fail("[[reference]] " + ref.name + " : donner UNE seule forme (valeur, maximum ou minimum)");
      if (r->contains("maximum")) {
        ref.kind = Reference::Kind::MAX;
        R.num(r, "maximum", ref.value);
      } else if (r->contains("minimum")) {
        ref.kind = Reference::Kind::MIN;
        R.num(r, "minimum", ref.value);
      } else {
        R.num(r, "valeur", ref.value);
      }
      R.num(r, "tolerance", ref.tolerance);
      R.integer(r, "dimension", ref.dimension);
      R.str(r, "source", ref.source);
      c.refs.push_back(ref);
    }
  }
  return R.ok();
}

// -----------------------------------------------------------------------------
// Écriture
// -----------------------------------------------------------------------------
// Nombre au format le plus court qui se relit à l'identique
std::string fmt(double x) {
  char b[40];
  for (int p = 6; p <= 17; ++p) {
    std::snprintf(b, sizeof b, "%.*g", p, x);
    if (std::strtod(b, nullptr) == x) break;
  }
  std::string s = b;
  // TOML : un réel doit avoir un point ou un exposant
  if (s.find_first_of(".eEn") == std::string::npos) s += ".0";
  return s;
}
std::string q(const std::string& s) {
  std::string o = "\"";
  for (char ch : s) {
    if (ch == '"' || ch == '\\') o += '\\';
    o += ch;
  }
  return o + "\"";
}
std::string b(bool v) { return v ? "true" : "false"; }
// Vecteur écrit en deux clés : "<k> = [x, y, z]" SANS la composante selon
// l'axe long, et "<k>_axe_long = .." : le fichier est le même en 2D et en 3D
std::string vecs(const std::string& k, const Vec& v, const char* unit) {
  std::string s = k + " = [";
  for (int i = 0; i < 3; ++i) s += (i ? ", " : "") + fmt(i < DIM - 1 ? v[i] : 0.0);
  return s + "]   " + unit + "\n" + k + "_axe_long = " + fmt(v[DIM - 1]) + "   # axe long : z en 3D, y en 2D\n";
}
std::string ax(int a) { return a < 0 ? "\"aucun\"" : a == DIM - 1 ? "\"long\"" : q(kAxes[a]); }
// Position géométrique (fiche 09) : DIM composantes
std::string pt(const Vec& v) {
  std::string s = "[";
  for (int i = 0; i < DIM; ++i) s += (i ? ", " : "") + fmt(v[i]);
  return s + "]";
}
std::string names(const std::vector<std::string>& v) {
  std::string s = "[";
  for (size_t i = 0; i < v.size(); ++i) s += (i ? ", " : "") + q(v[i]);
  return s + "]";
}
std::string nums(const std::vector<double>& v) {
  std::string s = "[";
  for (size_t i = 0; i < v.size(); ++i) s += (i ? ", " : "") + fmt(v[i]);
  return s + "]";
}

// Fiche 09 : régions, fonctions, CL et CI par région (rien si le cas n'en a pas)
void writeRegions(std::ostream& o, const ConditionsParams& B) {
  for (const Region& g : B.regions) {
    o << "[[conditions.region]]\nnom = " << q(g.name) << "\n";
    switch (g.shape) {
    case RegionShape::All: o << "forme = \"tout\"\n"; break;
    case RegionShape::Box: o << "forme = \"boite\"\nmin = " << pt(g.lo) << "   # [m]\nmax = " << pt(g.hi) << "\n"; break;
    case RegionShape::Sphere: o << "forme = \"sphere\"\ncentre = " << pt(g.center) << "\nrayon = " << fmt(g.radius) << "\n"; break;
    case RegionShape::Cylinder:
      o << "forme = \"cylindre\"\ncentre = " << pt(g.center) << "\nrayon = " << fmt(g.radius) << "\naxe = " << ax(g.axis)
        << "\nhauteur = " << fmt(g.height) << "   # [m] (0 : infini)\n";
      break;
    case RegionShape::HalfSpace:
      o << "forme = \"demi_espace\"\npoint = " << pt(g.point) << "\nnormale = " << pt(g.normal)
        << "   # (X - point).normale >= 0\n";
      break;
    case RegionShape::FreeSurface: o << "forme = \"surface_libre\"\nseuil = " << fmt(g.threshold) << "\n"; break;
    case RegionShape::Slab:
      o << "forme = \"tranche\"\naxe = " << ax(g.axis) << "\ncote = " << q(g.slabSide ? "max" : "min") << "\n";
      if (g.slabTol < 0) o << "epaisseur_dx = " << fmt(-g.slabTol) << "\n";
      else o << "epaisseur = " << fmt(g.slabTol) << "\n";
      break;
    }
    if (!g.orR.empty()) o << "ou = " << names(g.orR) << "\n";
    if (!g.andR.empty()) o << "et = " << names(g.andR) << "\n";
    if (!g.notR.empty()) o << "sauf = " << names(g.notR) << "\n";
    o << "\n";
  }
  for (const TimeFunction& f : B.functions) {
    o << "[[conditions.fonction]]\nnom = " << q(f.name) << "\n";
    switch (f.kind) {
    case FuncKind::Constant: o << "type = \"constante\"\nvaleur = " << fmt(f.value) << "\n"; break;
    case FuncKind::Ramp:
      o << "type = \"rampe\"\nduree = " << fmt(f.duration) << "   # [s]\nprofil = " << q(f.linear ? "lineaire" : "cosinus") << "\n";
      break;
    case FuncKind::Table: o << "type = \"table\"\nt = " << nums(f.t) << "   # [s]\nf = " << nums(f.f) << "\n"; break;
    case FuncKind::Sine:
      o << "type = \"sinus\"\namplitude = " << fmt(f.amp) << "\nfrequence = " << fmt(f.freq) << "   # [Hz]\nphase = "
        << fmt(f.phase) << "   # [rad]\ndecalage = " << fmt(f.offset) << "\n";
      break;
    }
    o << "\n";
  }
  const unsigned all = (1u << DIM) - 1;
  for (const RegionBC& c : B.regionBCs) {
    o << "[[conditions.cl]]\nregion = " << q(c.region) << "\n";
    switch (c.kind) {
    case RegionBCKind::Fixed: o << "type = \"encastre\"\n"; break;
    case RegionBCKind::Velocity: o << "type = \"vitesse\"\n" << vecs("vitesse", c.value, "# [m/s]"); break;
    case RegionBCKind::Displacement: o << "type = \"deplacement\"\n" << vecs("deplacement", c.value, "# [m]"); break;
    case RegionBCKind::Force: o << "type = \"force\"\n" << vecs("force", c.value, "# [N] force totale (2D : N/m)"); break;
    case RegionBCKind::Pressure:
      o << "type = \"pression\"\npression = " << fmt(c.scalar) << "   # [Pa]\n";
      if (c.hasNormal) o << "normale = " << pt(c.normal) << "\n";
      break;
    case RegionBCKind::Temperature: o << "type = \"temperature\"\ntemperature = " << fmt(c.scalar) << "   # [K]\n"; break;
    }
    const bool kin = c.kind == RegionBCKind::Fixed || c.kind == RegionBCKind::Velocity || c.kind == RegionBCKind::Displacement;
    if (kin && (c.mask & all) != all) {
      std::vector<std::string> comp;
      for (int d = 0; d < DIM; ++d)
        if ((c.mask >> d) & 1) comp.push_back(kAxes[d]);
      o << "composantes = " << names(comp) << "\n";
    }
    if (!c.func.empty()) o << "fonction = " << q(c.func) << "\n";
    o << "\n";
  }
  for (const RegionIC& c : B.regionICs) {
    o << "[[conditions.ci]]\nregion = " << q(c.region) << "\n";
    if (c.setV) o << vecs("vitesse", c.v, "# [m/s]");
    if (c.T > 0) o << "temperature = " << fmt(c.T) << "   # [K]\n";
    if (c.epsp >= 0) o << "epsp = " << fmt(c.epsp) << "   # deformation plastique initiale [-]\n";
    if (c.setSigma)
      o << "contrainte = " << nums(std::vector<double>(c.sigma.begin(), c.sigma.end()))
        << "   # [Pa] xx, yy, zz, yz, xz, xy\n";
    o << "\n";
  }
}

} // namespace

bool readCaseString(const std::string& text, CaseParams& c, std::string& err, const std::string& name) {
  Reader R;
  try {
    const toml::table root = toml::parse(text, name);
    readTable(root, c, R);
  } catch (const toml::parse_error& e) {
    std::ostringstream o;
    o << name << " ligne " << e.source().begin.line << " : " << e.description();
    err = o.str();
    return false;
  }
  if (!R.ok()) err = name + " : " + R.err;
  return R.ok();
}

bool readCaseFile(const std::string& path, CaseParams& c, std::string& err) {
  std::ifstream f(path);
  if (!f) {
    err = "impossible d'ouvrir " + path;
    return false;
  }
  std::stringstream ss;
  ss << f.rdbuf();
  return readCaseString(ss.str(), c, err, path);
}

std::string caseToToml(const CaseParams& c) {
  std::ostringstream o;
  const Material& M = c.mat;
  const MethodParams& m = c.method;
  const auto shape = c.geom.shape == Shape::Box ? "boite" : c.geom.shape == Shape::Cylinder ? "cylindre" : "barre_taylor";
  const double dxAll = (DIM == 2 && c.dx2d > 0) ? (c.dxFile > 0 ? c.dxFile : c.geom.dx) : c.geom.dx;
  const double dx2 = (DIM == 2 && c.dx2d > 0) ? c.geom.dx : c.dx2d;
  o << "# Cas du solveur SPG (unites SI). Toute cle absente prend sa valeur par defaut.\n"
    << "# Format : docs/etapes/08_logiciel.md\n"
    << "id = " << q(c.id) << "\n"
    << "titre = " << q(c.title) << "\n"
    << "etape = " << q(c.step) << "\n"
    << "attendu = " << q(c.expect) << "\n"
    << "dimension = " << c.dimension << "           # 0 : 2D et 3D ; 2 ou 3 : reserve a cette dimension\n\n";
  o << "[geometrie]\n"
    << "forme = " << q(shape) << "        # boite | cylindre | barre_taylor (axe long = dernier axe)\n"
    << "Lx = " << fmt(c.geom.Lx) << "\nLy = " << fmt(c.geom.Ly) << "\nLz = " << fmt(c.geom.Lz) << "   # boite [m]\n"
    << "rayon = " << fmt(c.geom.R) << "\nlongueur = " << fmt(c.geom.H) << "   # cylindre, barre [m]\n"
    << "dx = " << fmt(dxAll) << "          # espacement des particules [m]\n";
  if (dx2 > 0) o << "dx_2d = " << fmt(dx2) << "       # dx utilise en 2D [m]\n";
  o << "dz_axe = " << fmt(c.geom.dzAxis) << "       # > 0 : espacement selon l'axe long [m]\n"
    << "grille_perturbee = " << b(c.geom.random) << "\n";
  if (!c.removeRegions.empty()) {
    o << "enlever = [";
    for (size_t k = 0; k < c.removeRegions.size(); ++k) o << (k ? ", " : "") << q(c.removeRegions[k]);
    o << "]   # regions retirees a la generation\n";
  }
  o << "\n";
  o << "[materiau]\n"
    << "base = " << q(materialBaseOf(M.name)) << "   # cuivre_OFHC | aluminium_6061T6 | onde_elastique\n"
    << "nom = " << q(M.name) << "\n"
    << "rho0 = " << fmt(M.rho0) << "   # [kg/m3]\nE = " << fmt(M.E) << "   # [Pa]\nnu = " << fmt(M.nu) << "\n"
    << "plasticite = " << b(M.plastic) << "   # J2 + Johnson-Cook (grandes transformations)\n"
    << "A = " << fmt(M.A) << "\nB = " << fmt(M.B) << "   # [Pa]\nn = " << fmt(M.n) << "\nC = " << fmt(M.C)
    << "\nm = " << fmt(M.m) << "\neps0_point = " << fmt(M.epdot0) << "   # [1/s]\n"
    << "T_ambiante = " << fmt(M.Troom) << "\nT_fusion = " << fmt(M.Tmelt) << "   # [K]\n"
    << "cp = " << fmt(M.cp) << "   # [J/(kg K)]\nbeta = " << fmt(M.beta) << "   # Taylor-Quinney\n"
    << "kappa = " << fmt(M.kappa) << "   # conductivite [W/(m K)]\n"
    << "eos = " << b(M.eosGruneisen) << "   # pression par Mie-Gruneisen\n"
    << "eos_C0 = " << fmt(M.eosC0) << "\neos_S1 = " << fmt(M.eosS1) << "\neos_S2 = " << fmt(M.eosS2)
    << "\neos_S3 = " << fmt(M.eosS3) << "\neos_gamma0 = " << fmt(M.eosGamma0) << "\neos_a = " << fmt(M.eosA) << "\n\n";
  using RM = ExplicitDynamics::RateMeasure;
  o << "[methode]\n"
    << "support_d = " << fmt(m.supportFactor) << "   # support a = d dx\n"
    << "support_boite = " << b(m.boxSupport) << "\n"
    << "schema = " << q(m.scheme == DynScheme::DNI ? "DNI" : "MC-SPG") << "   # MC-SPG | DNI\n"
    << "positions = " << q(m.posUpdate == PositionUpdate::SMOOTHED ? "vitesse_lissee" : "interpolees") << "\n"
    << "vci = " << b(m.useVCI) << "\n"
    << "cinematique = " << q(m.kin == Kinematics::SMALL ? "petites" : "grandes") << "   # grandes | petites\n"
    << "smstep = " << m.smStep << "   # recalcul du noyau tous les N pas\n"
    << "dt_auto = " << b(m.autoDt) << "\nS = " << fmt(m.cflS) << "   # dt = S x support / c\n"
    << "dt_facteur = " << fmt(m.dtFactor) << "   # si dt_auto = false : dt = facteur x dx / c\n"
    << "recalcul_vitesse = " << q(resetVelocityName(m.resetVelocity)) << "\n"
    << "iterations_match = " << m.matchIterations << "\n"
    << "mesure_vitesse = "
    << q(m.rateMeasure == RM::PLASTIC ? "plastique" : m.rateMeasure == RM::TOTAL ? "totale" : "totale_filtree") << "\n"
    << "tau_filtre = " << fmt(m.rateFilterTau) << "   # [s]\n"
    << "symetrie = " << b(m.mirrorWall)
    << "   # mur sans frottement remplace par la barre miroir (choc symetrique)\n\n";
  o << "[physique]\n"
    << "rupture = " << b(c.physics.bondFailure) << "   # rupture par liens (etape 7b)\n"
    << "FS = " << fmt(c.physics.bondFS) << "\nSTRETCH = " << fmt(c.physics.bondStretch) << "\n"
    << "conduction = " << b(c.physics.conduction) << "   # etape 7c\n"
    << "thermique_tous_les = " << c.physics.thermalEvery << "   # 0 : schema decale de Pan\n\n";
  const ConditionsParams& B = c.bc;
  o << "[conditions]\n"
    << vecs("vitesse_initiale", B.v0, "# [m/s]")
    << "v0_lineaire_axe = " << ax(B.v0LinearAxis) << "\n"
    << "v0_lineaire_amplitude = " << fmt(B.v0LinearAmp) << "\n"
    << vecs("gravite", B.gravity, "# [m/s2]")
    << "temperature_initiale = " << fmt(B.T0) << "   # [K] (0 : T ambiante du materiau)\n"
    << "temperature_cos_amplitude = " << fmt(B.TcosAmp) << "   # [K] : + A cos(pi s / L) selon l'axe ci-dessous\n"
    << "temperature_cos_axe = " << ax(B.TcosAxis) << "\n"
    << "vitesse_angulaire = " << fmt(B.omega) << "   # [rad/s] rotation rigide initiale dans le plan (x, y)\n\n"
    << "[conditions.mur]\n"
    << "actif = " << b(B.wall) << "\naxe = " << ax(B.wallAxis) << "\nposition = " << fmt(B.wallPos)
    << "\nfrottement = " << fmt(B.wallMu) << "\n\n";
  const RigidWall& T = B.tool;
  o << "[conditions.outil]   # plan rigide mobile (coupe, etape 7b)\n"
    << "actif = " << b(T.enabled) << "\naxe = " << ax(T.axis) << "\nsens = " << fmt(T.sign)
    << "\nposition = " << fmt(T.pos) << "\nvitesse = " << fmt(T.vel) << "\naxe_limite = " << ax(T.limAxis)
    << "\nlimite_min = " << fmt(T.limMin) << "\nprofondeur = " << fmt(T.depth) << "\nfrottement = " << fmt(T.mu)
    << "\nt_rampe = " << fmt(T.tRamp) << "   # [s] montee en vitesse (0 : immediate)\n\n";
  for (const BCRule& r : B.rules) {
    o << "[[conditions.cl]]\n"
      << "axe = " << ax(r.axis) << "\ncote = " << q(r.side ? "max" : "min") << "\n";
    if (r.tolDx > 0) o << "epaisseur_dx = " << fmt(r.tolDx) << "   # en nombre de dx\n";
    else o << "epaisseur = " << fmt(r.tol) << "   # [m] (0 : une couche)\n";
    o << "type = " << q(r.kind == BC_FIXED ? "encastre" : r.kind == BC_VELOCITY ? "vitesse" : "libre") << "\n";
    if (r.kind == BC_VELOCITY) {
      o << vecs("vitesse", r.vel, "# [m/s]");
      o << "t_rampe = " << fmt(r.tRamp) << "   # [s] montee progressive 0 -> vitesse (profil 1 - cos ; 0 : immediate)\n";
    }
    o << "\n";
  }
  writeRegions(o, B);
  for (const Tool& T : c.tools) { // fiche 10
    o << "[[outil]]\nnom = " << q(T.name) << "\nforme = " << q(toolShapeName(T.shape))
      << "   # plan | sphere | cylindre | poincon | cone | matrice | arete | fraise\n" << vecs("position", T.pos0, "# [m]");
    std::string axs;
    for (int k = 0; k < DIM; ++k)
      if (std::abs(T.axis[k]) == 1.0) axs = std::string(T.axis[k] < 0 ? "-" : "") + (k == DIM - 1 ? "long" : kAxes[k]);
    o << "axe = " << (axs.empty() ? pt(T.axis) : q(axs)) << "   # vers la matiere (normale du plan, sens d'avance)\n";
    if (T.shape == ToolShape::Sphere || T.shape == ToolShape::Cylinder || T.shape == ToolShape::FlatPunch)
      o << "rayon = " << fmt(T.radius) << "   # [m]\n";
    if (T.shape == ToolShape::Die)
      o << "rayon_interieur = " << fmt(T.innerRadius) << "\nrayon_exterieur = " << fmt(T.outerRadius) << "   # [m] (0 : tres grand)\n";
    if (T.shape == ToolShape::Cone) o << "demi_angle = " << fmt(T.halfAngle) << "   # [degres]\n";
    if (T.shape == ToolShape::Edge || T.shape == ToolShape::Cutter) {
      if (T.shape == ToolShape::Cutter)
        o << "rayon = " << fmt(T.radius) << "   # [m]\ndents = " << T.teeth << "\nangle_initial = " << fmt(T.angle0)
          << "   # [degres] position de la dent 1 (0 : axe x)\n"
          << "hauteur = " << fmt(T.height)
          << "   # [m] 3D : longueur de la fraise le long de l'axe, de la face de bout (position) vers -axe (0 : 2 rayon)\n";
      o << "angle_coupe = " << fmt(T.rakeAngle) << "   # gamma [degres]\nangle_depouille = " << fmt(T.clearanceAngle)
        << "   # alpha [degres]\nlongueur_depouille = " << fmt(T.clearanceLength) << "   # [m] (0 : automatique)\n";
      if (T.shape == ToolShape::Edge && T.chipSide.norm() > 0) o << "cote_copeau = " << pt(T.chipSide) << "\n";
    }
    if (T.shape == ToolShape::FlatPunch || T.shape == ToolShape::Die || T.shape == ToolShape::Cylinder ||
        T.shape == ToolShape::Edge || T.shape == ToolShape::Cutter)
      o << "rayon_bord = " << fmt(T.edgeRadius) << "   # [m]\n";
    if (T.shape != ToolShape::Plane && T.shape != ToolShape::Sphere) o << "longueur = " << fmt(T.length) << "   # [m] (0 : automatique)\n";
    if (T.dispMode) o << vecs("deplacement", T.disp, "# [m] x fonction(t)");
    else o << vecs("vitesse", T.vel, "# [m/s] x fonction(t)");
    if (!T.func.empty()) o << "fonction = " << q(T.func) << "\n";
    if (T.omega != 0.0 || !T.funcRot.empty()) {
      o << "vitesse_rotation = " << fmt(T.omega) << "   # [rad/s] autour de l'axe\n";
      if (!T.funcRot.empty()) o << "fonction_rotation = " << q(T.funcRot) << "\n";
    }
    o << "frottement = " << fmt(T.mu) << "\n";
    if (T.depth > 0) o << "profondeur = " << fmt(T.depth) << "   # [m]\n";
    if (T.preHole) o << "pre_trou = true   # retirer a la generation les particules qui sont dans l'outil\n";
    o << "\n";
  }
  o << "[simulation]\nt_final = " << fmt(c.run.tFinal) << "   # [s]\n"
    << "thermique_seule = " << b(c.run.thermalOnly) << "   # conduction seule, mecanique figee (etape 7c)\n"
    << "analyse = " << q(analysisName(c.run.analysis))
    << "   # dynamique | fonctions_forme | lissage | patch_test | poutre | spectre (etapes 1 a 3)\n\n"
    << "[sorties]\nvtk_auto = " << b(c.out.autoExport) << "\nvtk_intervalle = " << fmt(c.out.interval) << "   # [s]\n"
    << "mesures = [";
  for (size_t i = 0; i < c.out.measures.size(); ++i) o << (i ? ", " : "") << q(c.out.measures[i]);
  o << "]   # mesures propres au cas (liste : docs/etapes/08_logiciel.md)\n";
  if (!c.refs.empty()) {
    o << "\n# Valeurs attendues (validation) : valeur + tolerance relative, ou maximum, ou minimum ;\n"
      << "# dimension = 2 ou 3 : la reference ne vaut que dans cette dimension\n";
    for (const Reference& r : c.refs) {
      o << "[[reference]]\nmesure = " << q(r.name) << "\n";
      if (r.kind == Reference::Kind::MAX) o << "maximum = " << fmt(r.value) << "\n";
      else if (r.kind == Reference::Kind::MIN) o << "minimum = " << fmt(r.value) << "\n";
      else o << "valeur = " << fmt(r.value) << "\ntolerance = " << fmt(r.tolerance) << "\n";
      if (r.dimension) o << "dimension = " << r.dimension << "\n";
      o << "source = " << q(r.source) << "\n\n";
    }
  }
  return o.str();
}

bool applyOverrides(CaseParams& c, const std::vector<std::string>& sets, std::string& err) {
  if (sets.empty()) return true;
  toml::table root;
  try {
    root = toml::parse(caseToToml(c));
  } catch (const toml::parse_error& e) {
    err = std::string("interne : ") + std::string(e.description());
    return false;
  }
  for (const std::string& a : sets) {
    const size_t eq = a.find('=');
    if (eq == std::string::npos || eq == 0) {
      err = "--set " + a + " : forme attendue section.cle=valeur";
      return false;
    }
    const std::string path = a.substr(0, eq), val = a.substr(eq + 1);
    // la valeur : un littéral TOML (nombre, true/false, "texte", [liste]) ou, à défaut, un texte
    toml::table one;
    try {
      one = toml::parse("v = " + val);
    } catch (const toml::parse_error&) {
      one = toml::table{{"v", val}};
    }
    // descente dans les tables
    toml::table* t = &root;
    size_t start = 0, dot;
    while ((dot = path.find('.', start)) != std::string::npos) {
      const std::string k = path.substr(start, dot - start);
      toml::table* sub = (*t)[k].as_table();
      if (!sub) {
        err = "--set " + a + " : section '" + k + "' inconnue";
        return false;
      }
      t = sub;
      start = dot + 1;
    }
    const std::string key = path.substr(start);
    if (path == "geometrie.dx") t->erase("dx_2d"); // dx imposé : aussi en 2D
    t->insert_or_assign(key, *one["v"].node());
  }
  std::ostringstream o;
  o << root;
  CaseParams r;
  if (!readCaseString(o.str(), r, err, "--set")) return false;
  c = r;
  return true;
}

std::string findCase(const std::string& n) {
  if (std::ifstream(n).good()) return n;
  const std::string p = casesDir() + "/" + n + (n.size() > 5 && n.substr(n.size() - 5) == ".toml" ? "" : ".toml");
  return std::ifstream(p).good() ? p : "";
}

bool writeCaseFile(const std::string& path, const CaseParams& c, std::string& err) {
  std::ofstream f(path);
  if (!f) {
    err = "impossible d'ecrire " + path;
    return false;
  }
  f << caseToToml(c);
  return bool(f);
}
