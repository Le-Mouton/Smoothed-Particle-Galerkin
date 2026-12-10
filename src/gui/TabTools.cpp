// =============================================================================
// gui/TabTools.cpp — outils rigides analytiques (fiche 10) dans l'interface
//
//   tabTools()         : éditeur des [[outil]] (onglet Conditions & contact)
//   updateToolMeshes() : dessin des outils dans la vue, à leur position actuelle
//   plotToolCurves()   : courbes effort-course (onglet Résultats)
//
// Dessin : la forme d'un outil est donnée par sa distance signée φ. On cherche
// son contour φ = 0 dans le demi-plan (r >= 0, z) du repère de l'outil (carrés
// marchants sur une grille) ; en 2D on dessine ce contour et son symétrique
// (r -> -r), en 3D on le fait tourner autour de l'axe (surface de révolution).
// Le contour est calculé une fois (quand la forme change), puis seulement
// déplacé à chaque image (position c et rotation propre de l'instantané).
// Arête et fraise en 3D (pas de révolution) : on prend le contour de leur SECTION
// (plan perpendiculaire à l'axe pour la fraise, plan (e, t) pour l'arête) et on
// l'extrude : fraise sur sa hauteur [−H, 0] le long de e, arête à travers la boîte.
// =============================================================================
#include "gui/App.hpp"

#include "polyscope/curve_network.h"
#include "polyscope/surface_mesh.h"

namespace gui {

namespace {

const char* kShapes[8] = {"plan", "sphere", "cylindre", "poincon plat", "cone", "matrice", "arete (coupe)", "fraise"};

// repère orthonormé (t1, t2) perpendiculaire à e (3D) ; en 2D t1 seul
void frame(const Vec& e, Vec& t1, Vec& t2) {
  t1 = Vec::Zero();
  t2 = Vec::Zero();
  if constexpr (DIM == 2) {
    t1[0] = -e[1];
    t1[1] = e[0];
  } else {
    const Eigen::Vector3d E(e[0], e[1], e[DIM - 1]);
    Eigen::Vector3d a = std::abs(E[0]) < 0.9 ? Eigen::Vector3d::UnitX() : Eigen::Vector3d::UnitY();
    const Eigen::Vector3d u = (a - a.dot(E) * E).normalized(), w = E.cross(u);
    for (int d = 0; d < DIM; ++d) t1[d] = u[d], t2[d] = w[d];
  }
}

// Boîte de la matière [m], élargie de 25 % : on ne dessine les outils que
// dedans (les surfaces infinies, plan et matrice, sont coupées à ses bords)
void sceneBox(Vec& lo, Vec& hi) {
  const GeometryParams& g = S.cas.geom;
  lo = Vec::Zero();
  hi = Vec::Zero();
  hi[0] = g.Lx;
  hi[1] = g.Ly;
  if constexpr (DIM == 3) hi[DIM - 1] = g.Lz;
  if (SNAP.n > 0 && (int)SNAP.x.size() == SNAP.n) {
    lo = hi = SNAP.x[0];
    for (const Vec& x : SNAP.x) lo = lo.cwiseMin(x), hi = hi.cwiseMax(x);
  }
  const double L = std::max((hi - lo).maxCoeff(), 1e-4);
  lo.array() -= 0.25 * L;
  hi.array() += 0.25 * L;
}

// Contour φ = 0 dans le plan (r, z) du repère de l'outil : segments (r, z).
// 2D : r de −R à R (le contour complet) ; 3D : r >= 0 (profil à faire tourner).
std::vector<std::array<double, 4>> profile(const Tool& T0) {
  Tool T = T0;
  T.angle0 = 0.0; // contour à angle nul : la vue applique l'angle courant
  const bool clip = !(T0.rotatesShape() && T0.omega != 0.0); // un outil qui tourne : pas de coupe à la boîte
  T.reset(); // pos = pos0 : on travaille dans le repère local (c = pos0)
  T.axis.normalize();
  Vec t1, t2;
  frame(T.axis, t1, t2);
  Vec lo, hi;
  sceneBox(lo, hi);
  double R = 0; // assez grand pour couvrir la boîte vue depuis c
  for (int m = 0; m < (1 << DIM); ++m) {
    Vec q;
    for (int d = 0; d < DIM; ++d) q[d] = (m >> d & 1) ? hi[d] : lo[d];
    R = std::max(R, (q - T.pos).norm());
  }
  if (!clip) R = 1.05 * T.reach(); // outil tournant : tout l'outil
  const int nr = DIM == 2 ? (clip ? 400 : 600) : 200, nz = clip ? 400 : 600;
  const double r0 = DIM == 2 ? -R : 0.0, r1 = R, z0 = -R, z1 = R;
  const double hr = (r1 - r0) / nr, hz = (z1 - z0) / nz;
  std::vector<double> phi((nr + 1) * (nz + 1));
  std::vector<char> in((nr + 1) * (nz + 1));
  for (int j = 0; j <= nz; ++j)
    for (int i = 0; i <= nr; ++i) {
      const Vec x = T.pos + (r0 + i * hr) * t1 + (z0 + j * hz) * T.axis;
      phi[j * (nr + 1) + i] = T.sdf(x);
      in[j * (nr + 1) + i] = (x.array() >= lo.array()).all() && (x.array() <= hi.array()).all();
    }
  std::vector<std::array<double, 4>> seg;
  auto P = [&](int i, int j) { return phi[j * (nr + 1) + i]; };
  for (int j = 0; j < nz; ++j)
    for (int i = 0; i < nr; ++i) {
      if (DIM == 2 && clip && !(in[j * (nr + 1) + i] && in[j * (nr + 1) + i + 1] && in[(j + 1) * (nr + 1) + i] &&
                        in[(j + 1) * (nr + 1) + i + 1]))
        continue;
      // coins (r, z, φ) du carré, dans l'ordre du tour
      const double c[4][3] = {{r0 + i * hr, z0 + j * hz, P(i, j)},
                              {r0 + (i + 1) * hr, z0 + j * hz, P(i + 1, j)},
                              {r0 + (i + 1) * hr, z0 + (j + 1) * hz, P(i + 1, j + 1)},
                              {r0 + i * hr, z0 + (j + 1) * hz, P(i, j + 1)}};
      double pts[4][2];
      int np = 0;
      for (int k = 0; k < 4 && np < 4; ++k) {
        const double* a = c[k];
        const double* b = c[(k + 1) % 4];
        if ((a[2] < 0) != (b[2] < 0)) {
          const double s = a[2] / (a[2] - b[2]);
          pts[np][0] = a[0] + s * (b[0] - a[0]);
          pts[np][1] = a[1] + s * (b[1] - a[1]);
          ++np;
        }
      }
      if (np >= 2) seg.push_back({pts[0][0], pts[0][1], pts[1][0], pts[1][1]});
      if (np == 4) seg.push_back({pts[2][0], pts[2][1], pts[3][0], pts[3][1]});
    }
  return seg;
}

// 3D, arête et fraise : repère (U, V) de la section et direction d'extrusion W
void sectionFrame(const Tool& T, Vec& U, Vec& V, Vec& W) {
  const Vec e = T.axis.normalized();
  if (T.shape == ToolShape::Cutter) {
    planeFrame(e, U, V);
    W = e;
  } else { // arête : section dans le plan (e, t), extrusion selon e × t
    U = e;
    V = edgeChipDir(T);
    W = Vec::Zero();
    if constexpr (DIM == 3) {
      const Eigen::Vector3d w = Eigen::Vector3d(e[0], e[1], e[2]).cross(Eigen::Vector3d(V[0], V[1], V[2]));
      for (int d = 0; d < DIM; ++d) W[d] = w[d];
    }
  }
}

// Contour de la section (u, v) d'une arête ou d'une fraise en 3D, et étendue
// [w0, w1] de l'extrusion (repère local, c = pos0, angle nul)
std::vector<std::array<double, 4>> section3D(const Tool& T0, double& w0, double& w1) {
  Tool T = T0;
  T.angle0 = 0.0;
  T.reset();
  Vec U, V, W;
  sectionFrame(T, U, V, W);
  const double R = 1.05 * T.reach();
  double wm = 0.0;
  if (T.shape == ToolShape::Cutter) {
    w0 = -T.cutterHeight();
    w1 = 0.0;
    wm = 0.5 * w0;
  } else {
    Vec lo, hi;
    sceneBox(lo, hi);
    w0 = 1e30;
    w1 = -1e30;
    for (int m = 0; m < (1 << DIM); ++m) {
      Vec q;
      for (int d = 0; d < DIM; ++d) q[d] = (m >> d & 1) ? hi[d] : lo[d];
      const double w = (q - T.pos).dot(W);
      w0 = std::min(w0, w);
      w1 = std::max(w1, w);
    }
  }
  const int N = 400;
  const double h = 2 * R / N;
  std::vector<double> phi((N + 1) * (N + 1));
  for (int j = 0; j <= N; ++j)
    for (int i = 0; i <= N; ++i)
      phi[j * (N + 1) + i] = T.sdf(T.pos + (-R + i * h) * U + (-R + j * h) * V + wm * W);
  std::vector<std::array<double, 4>> seg;
  for (int j = 0; j < N; ++j)
    for (int i = 0; i < N; ++i) {
      const double c[4][3] = {{-R + i * h, -R + j * h, phi[j * (N + 1) + i]},
                              {-R + (i + 1) * h, -R + j * h, phi[j * (N + 1) + i + 1]},
                              {-R + (i + 1) * h, -R + (j + 1) * h, phi[(j + 1) * (N + 1) + i + 1]},
                              {-R + i * h, -R + (j + 1) * h, phi[(j + 1) * (N + 1) + i]}};
      double pts[4][2];
      int np = 0;
      for (int k = 0; k < 4; ++k) {
        const double* a = c[k];
        const double* b = c[(k + 1) % 4];
        if ((a[2] < 0) != (b[2] < 0)) {
          const double s = a[2] / (a[2] - b[2]);
          pts[np][0] = a[0] + s * (b[0] - a[0]);
          pts[np][1] = a[1] + s * (b[1] - a[1]);
          ++np;
        }
      }
      if (np >= 2) seg.push_back({pts[0][0], pts[0][1], pts[1][0], pts[1][1]});
      if (np == 4) seg.push_back({pts[2][0], pts[2][1], pts[3][0], pts[3][1]});
    }
  return seg;
}

struct ToolMesh {
  std::string key;                         // forme + paramètres : recalcul si ça change
  std::vector<std::array<double, 4>> seg;  // contour local (r, z) ; 3D arête/fraise : section (u, v)
  double w0 = 0, w1 = 0;                   // 3D arête/fraise : étendue de l'extrusion [m]
};
std::vector<ToolMesh> meshes;

std::string shapeKey(const Tool& T, double L) {
  char b[400];
  std::snprintf(b, sizeof b, "%d %g %g %g %g %g %g %g %g %g %g %g %g %g %g %g %d %g %g %g %g %g", int(T.shape), T.radius,
                T.edgeRadius, T.length, T.innerRadius, T.outerRadius, T.halfAngle, T.axis[0], T.axis[1],
                T.axis[DIM - 1], T.pos0[0], T.pos0[DIM - 1], L, T.rakeAngle, T.clearanceAngle, T.clearanceLength,
                T.teeth, T.chipSide[0], T.chipSide[DIM - 1], T.omega, T.height, T.pos0[1]);
  return b;
}

std::string meshName(const Tool& T) { return "outil : " + T.name; }

// fonction du temps (liste des noms du cas ; "" : aucune, f = 1)
void funcCombo(const char* label, std::string& v) {
  const auto& fs = S.cas.bc.functions;
  if (ImGui::BeginCombo(label, v.empty() ? "(aucune : f = 1)" : v.c_str())) {
    if (ImGui::Selectable("(aucune : f = 1)", v.empty())) v.clear();
    for (const TimeFunction& f : fs)
      if (ImGui::Selectable(f.name.c_str(), f.name == v)) v = f.name;
    ImGui::EndCombo();
  }
}

void toolEditor(Tool& T) {
  char nm[128];
  std::snprintf(nm, sizeof nm, "%s", T.name.c_str());
  if (ImGui::InputText("nom", nm, sizeof nm)) T.name = nm;
  int k = int(T.shape);
  if (ImGui::Combo("forme", &k, kShapes, 8)) {
    T.shape = ToolShape(k);
    if (T.shape == ToolShape::Cutter && DIM == 3) {
      // valeurs sûres (fiche 11) : fraise de hauteur finie, profondeur d'action finie
      if (T.radius <= 0) T.radius = 0.25 * std::max(S.cas.geom.Lx, 1e-4);
      if (T.height <= 0) T.height = 2.0 * T.radius;
      if (T.depth <= 0) T.depth = 0.2 * T.radius;
    }
  }
  inputVec("position initiale c0 [m]", T.pos0);
  if (inputVec("axe e (vers la matiere)", T.axis) && T.axis.norm() == 0) T.axis[DIM - 1] = 1.0;
  helpMarker("Plan : e = normale cote matiere. Poincon, cone, matrice : e = sens d'avance (de l'outil vers\n"
             "la matiere). Sphere : e sert seulement a mesurer la course. Cylindre : e = axe du rouleau\n"
             "(ignore en 2D : le rouleau est un disque). La course est (c - c0).e\n"
             "Arete : e = vitesse de coupe, c0 = pointe. Fraise 2D : e = sens de l'avance, c0 = centre.\n"
             "Fraise 3D : e = axe de rotation, de la queue vers le bout ; c0 = centre de la face de bout ;\n"
             "le corps va de c0 a c0 - hauteur e. Course de la fraise : |c - c0|.");
  switch (T.shape) {
  case ToolShape::Plane: break;
  case ToolShape::Sphere: ImGui::InputDouble("rayon R [m]", &T.radius, 0, 0, "%.4g"); break;
  case ToolShape::Cylinder:
    ImGui::InputDouble("rayon R [m]", &T.radius, 0, 0, "%.4g");
    if (DIM == 3) {
      ImGui::InputDouble("longueur L [m] (0 : infinie)", &T.length, 0, 0, "%.4g");
      ImGui::InputDouble("rayon de bord [m]", &T.edgeRadius, 0, 0, "%.4g");
    }
    break;
  case ToolShape::FlatPunch:
    ImGui::InputDouble(DIM == 2 ? "demi-largeur R [m]" : "rayon R [m]", &T.radius, 0, 0, "%.4g");
    ImGui::InputDouble("rayon de bord r_b [m]", &T.edgeRadius, 0, 0, "%.4g");
    ImGui::InputDouble("longueur [m] (0 : 4 R)", &T.length, 0, 0, "%.4g");
    break;
  case ToolShape::Cone:
    ImGui::InputDouble("demi-angle [degres]", &T.halfAngle, 0, 0, "%.4g");
    ImGui::InputDouble("longueur [m] (0 : auto)", &T.length, 0, 0, "%.4g");
    break;
  case ToolShape::Edge:
  case ToolShape::Cutter:
    if (T.shape == ToolShape::Cutter) {
      ImGui::InputDouble("rayon de la fraise R [m]", &T.radius, 0, 0, "%.4g");
      ImGui::InputInt("dents", &T.teeth);
      T.teeth = std::max(T.teeth, 1);
      ImGui::InputDouble("angle initial de la dent 1 [degres]", &T.angle0, 0, 0, "%.4g");
      if (DIM == 3) {
        ImGui::InputDouble("hauteur de la fraise [m] (0 : 2 R)", &T.height, 0, 0, "%.4g");
        helpMarker("Longueur de la fraise le long de son axe e : de la face de bout (en c0, plate, sans dents\n"
                   "en bout) vers l'arriere (-e). Les dents sont droites (pas d'helice).");
      }
    } else {
      inputVec("cote du copeau", T.chipSide);
      helpMarker("Direction de la surface usinee vers le copeau (0 : axe long). L'axe e est la vitesse de coupe.");
    }
    ImGui::InputDouble("angle de coupe gamma [degres]", &T.rakeAngle, 0, 0, "%.4g");
    ImGui::InputDouble("angle de depouille alpha [degres]", &T.clearanceAngle, 0, 0, "%.4g");
    ImGui::InputDouble("rayon d'arete r_beta [m]", &T.edgeRadius, 0, 0, "%.4g");
    ImGui::InputDouble("longueur face de coupe [m] (0 : auto)", &T.length, 0, 0, "%.4g");
    ImGui::InputDouble("longueur face de depouille [m] (0 : auto)", &T.clearanceLength, 0, 0, "%.4g");
    break;
  case ToolShape::Die:
    ImGui::InputDouble("rayon du trou R_i [m]", &T.innerRadius, 0, 0, "%.4g");
    ImGui::InputDouble("rayon exterieur R_e [m] (0 : grand)", &T.outerRadius, 0, 0, "%.4g");
    ImGui::InputDouble("rayon de bord r_b [m]", &T.edgeRadius, 0, 0, "%.4g");
    ImGui::InputDouble("epaisseur [m] (0 : 2 R_i)", &T.length, 0, 0, "%.4g");
    break;
  }
  ImGui::Checkbox("deplacement impose (sinon : vitesse)", &T.dispMode);
  if (T.dispMode) inputVec("deplacement u [m] x f(t)", T.disp);
  else inputVec("vitesse V [m/s] x f(t)", T.vel);
  funcCombo("fonction f(t)", T.func);
  ImGui::InputDouble("vitesse de rotation [rad/s]", &T.omega, 0, 0, "%.4g");
  helpMarker("Rotation propre autour de e (rouleau, galet). Elle ne change pas la forme (toutes les formes\n"
             "sont de revolution autour de e), seulement la vitesse de la surface : V + omega e x (x - c).");
  if (T.omega != 0.0) funcCombo("fonction de la rotation", T.funcRot);
  ImGui::InputDouble("frottement mu (Coulomb)", &T.mu, 0, 0, "%.3g");
  ImGui::InputDouble("profondeur d'action [m] (0 : partout)", &T.depth, 0, 0, "%.4g");
  helpMarker("Le contact n'agit pas sur une particule a plus de cette profondeur DANS l'outil. Ce n'est pas\n"
             "la taille de l'outil (pour la fraise 3D : hauteur).");
  ImGui::Checkbox("pre-trou : retirer les particules dans l'outil au depart", &T.preHole);
  helpMarker("Sans cette case, un outil qui chevauche la matiere au depart (plus de dx/4) est REFUSE : le\n"
             "contact chasserait ces particules au premier pas (trou instantane). Avec : elles sont retirees\n"
             "a la generation (avant-trou a la forme de l'outil). Appliquer (regenerer) ensuite.");
  if (T.shape == ToolShape::Cutter && T.depth <= 0)
    ImGui::TextColored(ImVec4(1, 0.6f, 0.1f, 1), "Attention : profondeur d'action infinie : toute particule DANS la "
                       "fraise est chassee vers sa surface, meme au coeur (conseil : 0.2 R, la hauteur d'une dent).");
  if (DIM == 3 && (T.shape == ToolShape::Edge || (T.shape == ToolShape::Cylinder && T.length <= 0)))
    ImGui::TextColored(ImVec4(1, 0.6f, 0.1f, 1), "Attention : outil INFINI selon une direction (%s) : il traverse "
                       "toute la piece.", T.shape == ToolShape::Edge ? "le long de l'arete" : "son axe");
}

} // namespace

void tabTools() {
  std::vector<Tool>& tl = S.cas.tools;
  if (!ImGui::CollapsingHeader("Outils rigides avec contact (fiche 10)", ImGuiTreeNodeFlags_DefaultOpen)) return;
  ImGui::PushTextWrapPos(0);
  ImGui::TextDisabled("Un outil est une surface rigide SEPAREE de la piece (pas des particules) : une particule qui "
                      "entre dedans est remise sur la surface, sa vitesse normale devient celle de l'outil, le "
                      "frottement de Coulomb agit sur la vitesse tangentielle. Schema MC-SPG.");
  ImGui::PopTextWrapPos();
  int del = -1;
  for (size_t k = 0; k < tl.size(); ++k) {
    Tool& T = tl[k];
    ImGui::PushID(int(5000 + k));
    char head[200];
    std::snprintf(head, sizeof head, "%s (%s)###outil", T.name.c_str(), kShapes[int(T.shape)]);
    if (ImGui::TreeNode(head)) {
      toolEditor(T);
      if (ImGui::Button("Supprimer cet outil")) del = int(k);
      ImGui::TreePop();
    }
    ImGui::PopID();
  }
  if (del >= 0) tl.erase(tl.begin() + del);
  if (ImGui::Button("Ajouter un outil")) {
    Tool T;
    T.name = "outil_" + std::to_string(tl.size() + 1);
    T.shape = ToolShape::FlatPunch;
    T.axis = Vec::Zero();
    T.axis[DIM - 1] = -1.0; // vers le bas
    T.radius = 0.25 * std::max(S.cas.geom.Lx, 1e-4);
    T.pos0 = Vec::Zero();
    T.pos0[DIM - 1] = DIM == 2 ? S.cas.geom.Ly : S.cas.geom.Lz;
    tl.push_back(T);
  }
  for (const Tool& T : tl) {
    if ((!T.func.empty() && !findFunction(S.cas.bc.functions, T.func)) ||
        (!T.funcRot.empty() && !findFunction(S.cas.bc.functions, T.funcRot)))
      ImGui::TextColored(ImVec4(1, 0.4f, 0.3f, 1), "Outil '%s' : fonction introuvable", T.name.c_str());
    if (S.cas.method.scheme != DynScheme::MCSPG)
      ImGui::TextColored(ImVec4(1, 0.6f, 0.1f, 1), "Les outils demandent le schema MC-SPG (ignores en DNI)");
  }
  // effort actuel (dernière ligne des courbes du cas)
  if (!SNAP.curves.empty())
    for (const Tool& T : tl) {
      const auto it = std::find(SNAP.curveHeader.begin(), SNAP.curveHeader.end(), T.name + "_F");
      if (it == SNAP.curveHeader.end()) continue;
      const size_t c = it - SNAP.curveHeader.begin();
      const auto& row = SNAP.curves.back();
      if (c + 1 < row.size())
        ImGui::Text("%s : course %.4g mm, effort axial %.4g %s", T.name.c_str(), row[c - 1] * 1e3, row[c],
                    DIM == 2 ? "N/m" : "N");
    }
}

void updateToolMeshes() {
  const std::vector<Tool>& tl = S.cas.tools;
  // outils supprimés ou renommés : on retire leurs dessins
  static std::vector<std::string> shown;
  std::vector<std::string> now;
  for (const Tool& T : tl) now.push_back(meshName(T));
  for (const std::string& n : shown)
    if (std::find(now.begin(), now.end(), n) == now.end()) polyscope::removeStructure(n, false);
  shown = now;
  if (meshes.size() != tl.size()) meshes.assign(tl.size(), {});
  // recalcul du contour : forme changée ou régénération (pas à chaque image :
  // la boîte de coupe est prise sur les particules à ce moment-là)
  const double L = S.cas.geom.Lx + S.cas.geom.Ly + S.cas.geom.Lz + 1e-9 * SNAP.n;
  for (size_t k = 0; k < tl.size(); ++k) {
    const Tool& T = tl[k];
    if (T.axis.norm() == 0) continue;
    ToolMesh& M = meshes[k];
    const std::string key = shapeKey(T, L);
    if (key != M.key) {
      M.key = key;
      M.seg = (DIM == 3 && T.rotatesShape()) ? section3D(T, M.w0, M.w1) : profile(T);
      polyscope::removeStructure(meshName(T), false);
    }
    if (M.seg.empty()) continue;
    // pose : instantané du calcul si disponible, sinon position initiale
    const bool live = k < SNAP.toolPos.size() && SNAP.toolPos.size() == tl.size();
    const Vec c = live ? SNAP.toolPos[k] : T.pos0;
    const double ang = live ? SNAP.toolAngle[k] : (T.rotatesShape() ? T.angle0 * M_PI / 180.0 : 0.0);
    const Vec e = T.axis.normalized();
    Vec t1, t2;
    frame(e, t1, t2);
    if (DIM == 3 && T.rotatesShape()) {
      // section extrudée : chaque segment (u, v) donne un quadrilatère de w0 à w1 ;
      // la fraise tourne de sa rotation propre dans le plan (U, V)
      Vec U, Vv, W;
      sectionFrame(T, U, Vv, W);
      const double ca = T.shape == ToolShape::Cutter ? std::cos(ang) : 1.0;
      const double sa = T.shape == ToolShape::Cutter ? std::sin(ang) : 0.0;
      Eigen::MatrixXd V(4 * M.seg.size(), 3);
      Eigen::MatrixXi F(2 * M.seg.size(), 3);
      for (size_t s = 0; s < M.seg.size(); ++s) {
        const auto& g = M.seg[s];
        for (int q = 0; q < 2; ++q) {
          const double u = ca * g[2 * q] - sa * g[2 * q + 1], v = sa * g[2 * q] + ca * g[2 * q + 1];
          for (int m = 0; m < 2; ++m) {
            const Vec x = c + u * U + v * Vv + (m ? M.w1 : M.w0) * W;
            V.row(4 * s + 2 * q + m) << x[0], x[1], x[DIM - 1];
          }
        }
        const int i0 = int(4 * s);
        F.row(2 * s) << i0, i0 + 2, i0 + 1;
        F.row(2 * s + 1) << i0 + 1, i0 + 2, i0 + 3;
      }
      polyscope::SurfaceMesh* sm =
          polyscope::hasSurfaceMesh(meshName(T)) ? polyscope::getSurfaceMesh(meshName(T)) : nullptr;
      if (sm && sm->nVertices() == size_t(V.rows())) sm->updateVertexPositions(V);
      else {
        sm = polyscope::registerSurfaceMesh(meshName(T), V, F);
        sm->setSurfaceColor({0.55f, 0.55f, 0.6f});
        sm->setTransparency(0.6f);
        sm->setBackFacePolicy(polyscope::BackFacePolicy::Identical);
      }
    } else if constexpr (DIM == 2) {
      // contour complet, tourné de la rotation propre
      Eigen::MatrixXd V(2 * M.seg.size(), 2);
      Eigen::MatrixXi E(M.seg.size(), 2);
      const double ca = std::cos(ang), sa = std::sin(ang);
      auto put = [&](int row, double r, double z) {
        Vec d = r * t1 + z * e;
        V(row, 0) = c[0] + ca * d[0] - sa * d[1];
        V(row, 1) = c[1] + sa * d[0] + ca * d[1];
      };
      for (size_t s = 0; s < M.seg.size(); ++s) {
        const auto& g = M.seg[s];
        put(int(2 * s), g[0], g[1]);
        put(int(2 * s + 1), g[2], g[3]);
        E.row(s) << int(2 * s), int(2 * s + 1);
      }
      polyscope::CurveNetwork* cn =
          polyscope::hasCurveNetwork(meshName(T)) ? polyscope::getCurveNetwork(meshName(T)) : nullptr;
      if (cn && cn->nNodes() == size_t(V.rows())) cn->updateNodePositions2D(V);
      else {
        cn = polyscope::registerCurveNetwork2D(meshName(T), V, E);
        cn->setRadius(0.0015, true);
        cn->setColor({0.35f, 0.35f, 0.4f});
      }
    } else {
      // surface de révolution : chaque segment (r, z) balaie nTheta quadrilatères
      const int nTheta = 48;
      Eigen::MatrixXd V(2 * M.seg.size() * nTheta, 3);
      Eigen::MatrixXi F(2 * M.seg.size() * nTheta, 3);
      for (size_t s = 0; s < M.seg.size(); ++s) {
        const auto& g = M.seg[s];
        for (int a = 0; a < nTheta; ++a) {
          const double th = ang + 2.0 * M_PI * a / nTheta;
          for (int q = 0; q < 2; ++q) {
            const double r = g[2 * q], z = g[2 * q + 1];
            const Vec x = c + r * (std::cos(th) * t1 + std::sin(th) * t2) + z * e;
            V.row(2 * (s * nTheta + a) + q) << x[0], x[1], x[DIM - 1];
          }
        }
        for (int a = 0; a < nTheta; ++a) {
          const int b = (a + 1) % nTheta;
          const int i0 = int(2 * (s * nTheta + a)), i1 = i0 + 1, j0 = int(2 * (s * nTheta + b)), j1 = j0 + 1;
          F.row(2 * (s * nTheta + a)) << i0, j0, i1;
          F.row(2 * (s * nTheta + a) + 1) << i1, j0, j1;
        }
      }
      polyscope::SurfaceMesh* sm =
          polyscope::hasSurfaceMesh(meshName(T)) ? polyscope::getSurfaceMesh(meshName(T)) : nullptr;
      if (sm && sm->nVertices() == size_t(V.rows())) sm->updateVertexPositions(V);
      else {
        sm = polyscope::registerSurfaceMesh(meshName(T), V, F);
        sm->setSurfaceColor({0.55f, 0.55f, 0.6f});
        sm->setTransparency(0.6f);
        sm->setBackFacePolicy(polyscope::BackFacePolicy::Identical);
      }
    }
  }
}

// Courbe y(x) dessinée à la main (ImGui n'a que des courbes y(indice))
void plotXY(const char* title, const std::vector<double>& xs, const std::vector<double>& ys, const char* xl,
            const char* yl) {
  if (xs.size() < 2) return;
  double x0 = *std::min_element(xs.begin(), xs.end()), x1 = *std::max_element(xs.begin(), xs.end());
  double y0 = std::min(0.0, *std::min_element(ys.begin(), ys.end()));
  double y1 = std::max(0.0, *std::max_element(ys.begin(), ys.end()));
  if (x1 <= x0) x1 = x0 + 1e-30;
  if (y1 <= y0) y1 = y0 + 1e-30;
  if (std::strncmp(title, "##", 2) != 0) ImGui::Text("%s", title);
  const ImVec2 sz(320, 150);
  const ImVec2 p0 = ImGui::GetCursorScreenPos();
  ImGui::InvisibleButton(title, sz);
  ImDrawList* dl = ImGui::GetWindowDrawList();
  dl->AddRectFilled(p0, ImVec2(p0.x + sz.x, p0.y + sz.y), IM_COL32(30, 30, 36, 255));
  auto P = [&](double x, double y) {
    return ImVec2(p0.x + float((x - x0) / (x1 - x0)) * sz.x, p0.y + sz.y - float((y - y0) / (y1 - y0)) * sz.y);
  };
  dl->AddLine(P(x0, 0), P(x1, 0), IM_COL32(110, 110, 120, 255)); // F = 0
  const size_t stride = std::max<size_t>(1, xs.size() / 800);
  for (size_t k = stride; k < xs.size(); k += stride)
    dl->AddLine(P(xs[k - stride], ys[k - stride]), P(xs[k], ys[k]), IM_COL32(90, 170, 250, 255), 1.5f);
  if (ImGui::IsItemHovered()) { // valeur la plus proche du curseur
    const double mx = x0 + (ImGui::GetIO().MousePos.x - p0.x) / sz.x * (x1 - x0);
    size_t best = 0;
    for (size_t k = 0; k < xs.size(); ++k)
      if (std::abs(xs[k] - mx) < std::abs(xs[best] - mx)) best = k;
    dl->AddCircleFilled(P(xs[best], ys[best]), 4, IM_COL32(250, 250, 250, 255));
    ImGui::SetTooltip("%s = %.4g\n%s = %.4g", xl, xs[best], yl, ys[best]);
  }
  ImGui::TextDisabled("%s : %.3g .. %.3g    %s : %.3g .. %.3g", xl, x0, x1, yl, y0, y1);
}

void plotToolCurves() {
  for (const Tool& T : S.cas.tools) {
    const auto it = std::find(SNAP.curveHeader.begin(), SNAP.curveHeader.end(), T.name + "_course");
    if (it == SNAP.curveHeader.end() || SNAP.curves.size() < 2) continue;
    const size_t c = it - SNAP.curveHeader.begin();
    std::vector<double> d, F;
    for (const auto& row : SNAP.curves)
      if (c + 1 < row.size()) d.push_back(row[c] * 1e3), F.push_back(row[c + 1]);
    ImGui::SeparatorText(("Outil " + T.name + " : effort - course").c_str());
    plotXY(("##fc_" + T.name).c_str(), d, F, "course [mm]", DIM == 2 ? "F axial [N/m]" : "F axial [N]");
    ImGui::TextDisabled("Fichier : outil_%s.csv (Exporter CSV) ; F > 0 : l'outil pousse la matiere selon e.\n"
                        "Demi- / quart de modele : effort sur la partie calculee (x 2 / x 4 pour la piece entiere).",
                        T.name.c_str());
  }
}

} // namespace gui
