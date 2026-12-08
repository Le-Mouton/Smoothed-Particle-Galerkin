#pragma once
// =============================================================================
//  Config.hpp — choix de la dimension et types vectoriels de base
//
//  La dimension DIM est fixée à la COMPILATION (option CMake) :
//    spg2d est compilé avec SPG_DIM=2, spg3d avec SPG_DIM=3.
//  Avantage : Eigen connaît la taille des vecteurs à l'avance -> code rapide,
//  et le même code source sert pour la 2D et la 3D.
//
//  Unités : tout le code est en SI (m, kg, s, Pa, K).
// =============================================================================
#include <Eigen/Dense>

#ifndef SPG_DIM
#define SPG_DIM 3
#endif

static_assert(SPG_DIM == 2 || SPG_DIM == 3, "SPG_DIM doit valoir 2 ou 3");

constexpr int DIM = SPG_DIM;

using Vec = Eigen::Matrix<double, DIM, 1>;   // vecteur (position, vitesse...)
using Mat = Eigen::Matrix<double, DIM, DIM>; // matrice (gradient de déformation F...)
