#include "Cases.hpp"

#include <cmath>

CaseParams caseOndeBarre() {
  CaseParams c;
  c.id = "onde_barre";
  c.title = "Onde elastique dans une barre encastree";
  c.step = "4";
  c.expect = "u du bout = triangle d'amplitude 0.1 m, periode 40 s (courbe exacte superposee)";
  c.geom.shape = Shape::Box;
  c.geom.Lx = 10.0;
  c.geom.Ly = 1.2;
  c.geom.Lz = 1.2;
  setDx(c, 0.2, 0.1);
  c.mat = ondeElastique();
  BCRule r;
  r.axis = 0;
  r.side = 0;
  r.tolDx = 0.6;
  r.kind = BC_FIXED;
  c.bc.rules.push_back(r);
  c.bc.v0[0] = -0.01;
  c.method.dtFactor = 0.5;
  c.run.tFinal = 120.0;
  c.out.interval = 2.0;
  c.out.measures = {"erreur_bout"};
  c.refs.push_back({Reference::Kind::MAX, "erreur_bout", 0.05, 0.0, 0,
                    "solution exacte (serie de Fourier) ; fiche 04 : ~0.02 en MC-SPG"});
  return c;
}

CaseParams caseTaylor(bool plastic, bool aluminium) {
  CaseParams c;
  c.step = plastic ? "6" : "4-5";
  c.geom.shape = Shape::TaylorBar;
  setDx(c, 0.5e-3, 0.25e-3);
  double v0;
  if (aluminium) {
    c.id = "taylor_aluminium";
    c.title = "Barre de Taylor aluminium 6061-T6, 373 m/s";
    c.mat = aluminium6061T6();
    c.geom.R = 0.5 * 7.82e-3;
    c.geom.H = 23.46e-3;
    v0 = 373.0;
  } else {
    c.id = plastic ? "taylor_cuivre" : "taylor_elastique";
    c.title = plastic ? "Barre de Taylor cuivre OFHC, 190 m/s" : "Barre de Taylor ELASTIQUE (cuivre, 190 m/s)";
    c.mat = cuivreOFHC();
    c.geom.R = 0.5 * 7.6e-3;
    c.geom.H = 25.4e-3;
    v0 = 190.0;
  }
  c.mat.plastic = plastic;
  c.expect = plastic ? "3D, 80 us : Lf ~ 17.3 mm (essai 16.2), Df ~ 14.2 (13.5), W ~ 9.7 (10.1)"
                     : "la barre rebondit sur le mur (materiau elastique, resultat non physique)";
  c.bc.v0[DIM - 1] = -v0;
  c.bc.wall = true;
  c.bc.wallAxis = DIM - 1;
  c.bc.wallPos = 0.0;
  c.method.dtFactor = 0.3;
  c.run.tFinal = 80e-6;
  if (plastic) {
    c.out.measures = {"Lf", "Df", "W"};
    if (!aluminium) { // non-régression du code à dx 0.5 mm (3D) / 0.25 mm (2D)
      const char* src3 = "non-regression dx 0.5 mm (9 dec. 2026) ; converge vers 17.35/14.2/9.7 mm ; essai 16.2/13.5/10.1";
      const char* src2 = "non-regression dx 0.25 mm (9 dec. 2026) ; 2D = deformations planes, pas comparable a l'essai";
      c.refs.push_back({Reference::Kind::VALUE, "Lf", 17.19e-3, 0.01, 3, src3});
      c.refs.push_back({Reference::Kind::VALUE, "Df", 13.66e-3, 0.02, 3, src3});
      c.refs.push_back({Reference::Kind::VALUE, "W", 9.58e-3, 0.02, 3, src3});
      c.refs.push_back({Reference::Kind::VALUE, "Lf", 18.10e-3, 0.01, 2, src2});
      c.refs.push_back({Reference::Kind::VALUE, "Df", 21.66e-3, 0.02, 2, src2});
    }
  } else {
    c.out.measures = {"v_moyenne_axe_long"};
    c.refs.push_back({Reference::Kind::MIN, "v_moyenne_axe_long", 0.0, 0.0, 0,
                      "la barre elastique rebondit (test_stability)"});
  }
  return c;
}

CaseParams caseTaylorFrottementEos() {
  CaseParams c = caseTaylor(true);
  c.id = "taylor_frottement_eos";
  c.title = "Barre de Taylor cuivre, frottement mu = 0.1 + EOS Mie-Gruneisen";
  c.step = "7a";
  c.expect = "3D : pied plus etroit qu'a mu = 0 (Df ~ 13.4 mm), Lf ~ 17.45 mm (fiche 07a)";
  c.bc.wallMu = 0.1;
  c.mat.eosGruneisen = true;
  c.refs.clear();
  const char* src3 = "non-regression dx 0.5 mm (9 dec. 2026) ; fiche 07a : le frottement retrecit le pied";
  c.refs.push_back({Reference::Kind::VALUE, "Lf", 17.32e-3, 0.01, 3, src3});
  c.refs.push_back({Reference::Kind::VALUE, "Df", 12.99e-3, 0.02, 3, src3});
  c.refs.push_back({Reference::Kind::VALUE, "W", 9.73e-3, 0.02, 3, src3});
  c.refs.push_back({Reference::Kind::VALUE, "Df", 19.90e-3, 0.02, 2, "non-regression dx 0.25 mm (2D)"});
  return c;
}

CaseParams caseTraction() {
  CaseParams c;
  c.id = "eprouvette_traction";
  c.title = "Eprouvette en traction avec rupture par liens";
  c.step = "7b";
  c.expect = "striction puis rupture en deux morceaux ; champ 'damage' = fraction de liens rompus";
  c.geom.shape = Shape::Box;
  c.geom.Lx = 20e-3;
  c.geom.Ly = 4e-3;
  c.geom.Lz = 4e-3;
  setDx(c, 0.4e-3, 0.25e-3);
  c.mat = cuivreOFHC();
  c.mat.plastic = true;
  c.physics.bondFailure = true;
  const double v = 10.0;
  for (int side = 0; side < 2; ++side) {
    BCRule r;
    r.axis = 0;
    r.side = side;
    r.tolDx = 1.5;
    r.kind = BC_VELOCITY;
    r.vel[0] = side ? v : -v;
    c.bc.rules.push_back(r);
  }
  c.bc.v0LinearAxis = 0; // pas de choc au départ : v linéaire entre les mors
  c.bc.v0LinearAmp = v;
  c.method.dtFactor = 0.3;
  c.run.tFinal = 0.5 * c.geom.Lx / (2 * v); // allongement 50 %
  c.out.measures = {"morceaux"};
  c.refs.push_back({Reference::Kind::MIN, "morceaux", 2.0, 0.0, 0, "l'eprouvette casse (fiche 07b)"});
  return c;
}

CaseParams caseDiffusion() {
  CaseParams c;
  c.id = "diffusion_1d";
  c.title = "Diffusion de la chaleur dans une barre isolee (conduction seule)";
  c.step = "7c";
  c.expect = "T = 300 + 100 cos(pi x / L) e^(-t/tau) : a t = tau, amplitude 100/e = 36.8 K (solution exacte)";
  const double L = 10e-3;
  c.geom.shape = Shape::Box;
  c.geom.Lx = L;
  c.geom.Ly = 1e-3;
  c.geom.Lz = 1e-3;
  setDx(c, 0.25e-3);
  c.mat = cuivreOFHC(); // élastique ; κ = 386 W/(m K)
  c.physics.conduction = true;
  c.bc.T0 = 300.0;
  c.bc.TcosAmp = 100.0;
  c.bc.TcosAxis = 0;
  const double alpha = c.mat.kappa / (c.mat.rho0 * c.mat.cp);
  c.run.tFinal = L * L / (alpha * M_PI * M_PI); // τ : amplitude divisée par e
  c.run.thermalOnly = true;
  c.out.interval = c.run.tFinal / 20;
  c.out.measures = {"erreur_T", "derive_energie_thermique"};
  c.refs.push_back({Reference::Kind::MAX, "erreur_T", 0.005, 0.0, 0, "solution exacte ; fiche 07c : 2.6e-3 a dx 0.25 mm"});
  c.refs.push_back({Reference::Kind::MAX, "derive_energie_thermique", 1e-12, 0.0, 0,
                    "conservation exacte (partition de l'unite), fiche 07c"});
  return c;
}

CaseParams caseCoupe(double dx, double v, double travel) {
  CaseParams c;
  c.id = "coupe_orthogonale";
  c.title = "Coupe orthogonale simplifiee (2D)";
  c.step = "7b";
  c.expect = "separation le long de la ligne de coupe, debris ; Fx moyen ~ 1.7 MN/m a dx 0.2 mm (fiche 07b)";
  const double L = 20e-3, H = 4e-3, cut = 1.0e-3;
  c.geom.shape = Shape::Box;
  c.geom.Lx = L;
  c.geom.Ly = H;
  c.geom.Lz = H;
  setDx(c, dx);
  c.dimension = 2;
  c.mat = cuivreOFHC();
  c.mat.plastic = true;
  c.physics.bondFailure = true;
  // Encastrement : bas de la pièce et bout droit, deux couches chacun.
  // (Tolérances choisies loin d'un centre de particule : pas d'égalité flottante.)
  BCRule bottom;
  bottom.axis = 1;
  bottom.side = 0;
  bottom.tolDx = 1.5;
  c.bc.rules.push_back(bottom);
  BCRule right = bottom;
  right.axis = 0;
  right.side = 1;
  right.tolDx = 1.5;
  c.bc.rules.push_back(right);
  RigidWall& t = c.bc.tool;
  t.enabled = true;
  t.axis = 0;
  t.sign = 1.0;       // la matière est devant l'outil (x > pos)
  t.pos = 0.0;        // face gauche de la pièce
  t.vel = v;
  t.limAxis = 1;
  t.limMin = H - cut; // arête de l'outil : 1 mm sous la surface
  t.depth = 0.75 * dx;
  t.mu = 0.5;
  c.run.tFinal = travel / v;
  c.out.interval = c.run.tFinal / 40;
  c.out.measures = {"Fx_outil_moyen"};
  c.refs.push_back({Reference::Kind::VALUE, "Fx_outil_moyen", 1.71e6, 0.05, 2,
                    "fiche 07b (dx 0.2 mm, FS 0.4) ; force peu sensible a FS"});
  return c;
}

// -----------------------------------------------------------------------------
// Étapes 1 à 3 : contrôles de la méthode (analyses, sans calcul en temps)
// -----------------------------------------------------------------------------
namespace {
CaseParams analysisBox(const char* id, const char* title, const char* step, const char* expect, Analysis a,
                       double L, double dx3, double dx2) {
  CaseParams c;
  c.id = id;
  c.title = title;
  c.step = step;
  c.expect = expect;
  c.geom.shape = Shape::Box;
  c.geom.Lx = c.geom.Ly = c.geom.Lz = L;
  setDx(c, dx3, dx2);
  c.mat = aluminium6061T6(); // élastique (seuls E et nu servent)
  c.run.analysis = a;
  c.out.autoExport = false;
  return c;
}
} // namespace

CaseParams caseFonctionsForme() {
  CaseParams c = analysisBox("fonctions_forme", "Fonctions de forme RK sur une grille perturbee", "1",
                             "reproduction exacte des fonctions constantes et lineaires (erreurs ~1e-14), "
                             "meme sur une grille perturbee, aucune particule degeneree",
                             Analysis::ShapeFunctions, 10e-3, 1e-3, 0.5e-3);
  c.geom.random = true;
  c.refs.push_back({Reference::Kind::MAX, "rk_degenerees", 0, 0.0, 0, "matrice des moments inversible partout (fiche 01)"});
  c.refs.push_back({Reference::Kind::MAX, "erreur_somme_psi", 1e-12, 0.0, 0, "reproduction exacte (precision machine), fiche 01"});
  c.refs.push_back({Reference::Kind::MAX, "erreur_lineaire", 1e-12, 0.0, 0, "reproduction exacte (precision machine), fiche 01"});
  c.refs.push_back({Reference::Kind::MAX, "erreur_somme_grad", 1e-10, 0.0, 0, "gradients exacts pour les champs lineaires, fiche 01"});
  c.refs.push_back({Reference::Kind::MAX, "erreur_grad_lineaire", 1e-10, 0.0, 0, "gradients exacts pour les champs lineaires, fiche 01"});
  return c;
}

CaseParams caseLissage() {
  CaseParams c = analysisBox("lissage", "Lissage SPG : A = P P sur une grille reguliere", "2",
                     "A conserve les champs lineaires et la masse ; un champ lisse passe (rapport ~1), "
                     "le damier est fortement attenue",
                     Analysis::Smoothing, 10e-3, 0.5e-3, 0.5e-3);
  c.refs.push_back({Reference::Kind::MAX, "erreur_A1", 1e-12, 0.0, 0, "A 1 = 1 exactement (fiche 02)"});
  c.refs.push_back({Reference::Kind::MAX, "erreur_AX", 1e-12, 0.0, 0, "A X = X exactement (fiche 02)"});
  c.refs.push_back({Reference::Kind::MAX, "erreur_masse", 1e-12, 0.0, 0, "masse totale conservee (fiche 02)"});
  c.refs.push_back({Reference::Kind::MAX, "masses_negatives", 0, 0.0, 0, "m_RS > 0 sur grille reguliere (fiche 02)"});
  c.refs.push_back({Reference::Kind::MIN, "attenuation_lisse", 0.95, 0.0, 0, "fiche 02 : ||A u|| / ||u|| ~ 0.99 pour un sinus"});
  c.refs.push_back({Reference::Kind::MAX, "attenuation_damier", 0.1, 0.0, 0, "fiche 02 : damier fortement attenue (0.04 en 2D, 0.006 en 3D)"});
  return c;
}

CaseParams casePatchTest() {
  CaseParams c = analysisBox("patch_test", "Patch test lineaire (elasticite statique, SPG)", "3",
                             "u = u0 + G X impose sur le bord : u et sigma presque exacts a l'interieur "
                             "(la DNI, et donc SPG, ne passe pas exactement le patch test : erreur de quelques 1e-3)",
                             Analysis::PatchTest, 10e-3, 2e-3, 1e-3);
  c.method.supportFactor = 1.5;
  c.refs.push_back({Reference::Kind::MAX, "erreur_u", 1e-3, 0.0, 0, "fiche 03 : 1.6e-4 (2D), 4.7e-4 (3D)"});
  c.refs.push_back({Reference::Kind::MAX, "erreur_sigma", 0.05, 0.0, 0, "fiche 03 : 0.7 % (2D), 1.2 % (3D) ; la DNI n'est pas exacte"});
  return c;
}

CaseParams casePoutre() {
  CaseParams c = analysisBox("poutre_timoshenko", "Poutre console de Timoshenko (elasticite statique, SPG, 2D)",
                             "3", "deplacement et contrainte proches de la solution exacte (Timoshenko & Goodier), "
                                  "convergence d'ordre 2 en deplacement quand dx diminue",
                             Analysis::Beam, 12e-3, 0.75e-3, 0.75e-3);
  c.geom.Lx = 48e-3;
  c.dimension = 2;
  c.method.supportFactor = 1.5;
  c.refs.push_back({Reference::Kind::MAX, "erreur_u_L2", 0.02, 0.0, 0, "fiche 03 : 1.1 % a 17 particules sur la hauteur, ordre 2"});
  c.refs.push_back({Reference::Kind::MAX, "erreur_sigma_xx", 0.04, 0.0, 0, "fiche 03 : 2 %"});
  return c;
}

CaseParams caseSpectre() {
  CaseParams c = analysisBox("spectre", "Spectre du carre libre : DNI contre SPG", "3",
                             "pas de mode nul en trop ; le damier coute plus cher en SPG qu'en DNI "
                             "(rapport > 1) : SPG le raidit",
                             Analysis::Spectrum, 11e-3, 2.2e-3, 1e-3);
  c.method.supportFactor = 1.5;
  c.refs.push_back({Reference::Kind::MAX, "modes_nuls_en_trop_dni", 0, 0.0, 0, "seuls les modes rigides sont nuls (fiche 03)"});
  c.refs.push_back({Reference::Kind::MAX, "modes_nuls_en_trop_spg", 0, 0.0, 0, "seuls les modes rigides sont nuls (fiche 03)"});
  c.refs.push_back({Reference::Kind::MIN, "rapport_damier_spg_dni", 1, 0.0, 0, "fiche 03 : SPG raidit le damier (2.4 en 2D, 3.9 en 3D)"});
  return c;
}

// -----------------------------------------------------------------------------
// Étape 5 : grandes transformations
// -----------------------------------------------------------------------------
CaseParams caseRotation() {
  CaseParams c;
  c.id = "bloc_rotation";
  c.title = "Bloc libre en rotation (quart de tour)";
  c.step = "5";
  c.expect = "en grandes transformations le bloc tourne sans se deformer : moment cinetique conserve, "
             "contrainte de l'ordre de la contrainte centrifuge seulement";
  c.geom.shape = Shape::Box;
  c.geom.Lx = c.geom.Ly = c.geom.Lz = 1.0;
  setDx(c, 0.1, 0.05);
  c.mat = ondeElastique();
  c.mat.nu = 0.3;
  c.bc.omega = 2 * M_PI / 100.0; // 1 tour en 100 s : rho w^2 R^2 ~ 0.1 Pa << E
  c.run.tFinal = 25.0;
  c.out.interval = 1.0;
  c.out.measures = {"derive_moment_cinetique", "contrainte_parasite"};
  c.refs.push_back({Reference::Kind::MAX, "derive_moment_cinetique", 1e-2, 0.0, 0, "fiche 05 : 9e-4 (2D), 2.7e-3 (3D)"});
  c.refs.push_back({Reference::Kind::MAX, "contrainte_parasite", 3, 0.0, 0, "fiche 05 : contrainte de l'ordre de la centrifuge (0.26 en 2D, 0.61 en 3D)"});
  return c;
}

CaseParams caseBarreTiree() {
  CaseParams c;
  c.id = "barre_tiree";
  c.title = "Barre tiree lentement a +3 % (montee en vitesse progressive)";
  c.step = "5";
  c.expect = "sigma_xx au centre = E' ln(lambda) (hypoelasticite de Jaumann, contrainte uniaxiale)";
  c.geom.shape = Shape::Box;
  c.geom.Lx = 4.0;
  c.geom.Ly = c.geom.Lz = 0.6;
  setDx(c, 0.1);
  c.mat = ondeElastique();
  c.mat.nu = 0.3;
  BCRule fixed;
  fixed.axis = 0;
  fixed.side = 0;
  fixed.tolDx = 0.6;
  fixed.kind = BC_FIXED;
  c.bc.rules.push_back(fixed);
  BCRule pull = fixed;
  pull.side = 1;
  pull.kind = BC_VELOCITY;
  pull.vel[0] = 0.03 * 4.0 / 55.0; // +3 % en 55 s (rampe de 10 s comprise)
  pull.tRamp = 10.0;
  c.bc.rules.push_back(pull);
  c.run.tFinal = 60.0;
  c.out.interval = 2.0;
  c.out.measures = {"erreur_traction"};
  c.refs.push_back({Reference::Kind::MAX, "erreur_traction", 0.02, 0.0, 0, "fiche 05 : 0.5 % (2D), 0.4 % (3D) a dx 0.1"});
  return c;
}

std::vector<CaseParams> allCases() {
  std::vector<CaseParams> v = {caseFonctionsForme(), caseLissage(), casePatchTest(), caseSpectre(),
                               caseOndeBarre(), caseRotation(), caseBarreTiree(), caseTaylor(false),
                               caseTaylor(true), caseTaylor(true, true), caseTaylorFrottementEos(), caseTraction(),
                               caseDiffusion()};
  if (DIM == 2) v.push_back(casePoutre());
  if (DIM == 2) v.push_back(caseCoupe());
  return v;
}
