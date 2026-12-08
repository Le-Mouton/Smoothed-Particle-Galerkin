# =============================================================================
#  Solveur SPG (Smoothed Particle Galerkin) — squelette de l'environnement
#
#  Compilation :
#     cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
#     cmake --build build -j
#
#  Produit deux exécutables :
#     build/spg2d   (DIM = 2, déformations planes)
#     build/spg3d   (DIM = 3)
#  Option -DSPG_DIM=2 ou 3 pour n'en construire qu'un seul (par défaut : les deux).
# =============================================================================
cmake_minimum_required(VERSION 3.25)
project(SPGSolver LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Type de compilation" FORCE)
endif()

set(SPG_DIM "both" CACHE STRING "Dimension à compiler : 2, 3 ou both")
set_property(CACHE SPG_DIM PROPERTY STRINGS 2 3 both)
option(SPG_USE_OPENMP "Paralléliser avec OpenMP si disponible" ON)

# CMake 4 refuse les vieux CMakeLists de certaines dépendances : on autorise.
set(CMAKE_POLICY_VERSION_MINIMUM 3.5 CACHE STRING "" FORCE)

# ----------------------------------------------------------------------------
# Eigen (algèbre linéaire) : installé par Homebrew (brew install eigen)
# ----------------------------------------------------------------------------
find_package(Eigen3 REQUIRED NO_MODULE)

# ----------------------------------------------------------------------------
# Polyscope (visualisation 3D + Dear ImGui), téléchargé automatiquement
# ----------------------------------------------------------------------------
include(FetchContent)
set(FETCHCONTENT_QUIET OFF)
FetchContent_Declare(
  polyscope
  GIT_REPOSITORY https://github.com/nmwsharp/polyscope.git
  GIT_TAG        v2.6.1
  SYSTEM         # avertissements des en-têtes de Polyscope ignorés
)
FetchContent_MakeAvailable(polyscope)

# ----------------------------------------------------------------------------
# OpenMP (facultatif). Sur macOS, Apple clang a besoin de libomp de Homebrew.
# ----------------------------------------------------------------------------
set(SPG_OPENMP_OK OFF)
if(SPG_USE_OPENMP)
  if(APPLE)
    execute_process(COMMAND brew --prefix libomp
                    OUTPUT_VARIABLE LIBOMP_PREFIX
                    OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
    if(LIBOMP_PREFIX AND EXISTS "${LIBOMP_PREFIX}/lib/libomp.dylib")
      set(OpenMP_CXX_FLAGS "-Xpreprocessor -fopenmp -I${LIBOMP_PREFIX}/include")
      set(OpenMP_CXX_LIB_NAMES "omp")
      set(OpenMP_omp_LIBRARY "${LIBOMP_PREFIX}/lib/libomp.dylib")
    endif()
  endif()
  find_package(OpenMP COMPONENTS CXX)
  if(OpenMP_CXX_FOUND)
    set(SPG_OPENMP_OK ON)
    message(STATUS "SPG : OpenMP activé")
  else()
    message(STATUS "SPG : OpenMP introuvable, compilation séquentielle")
  endif()
endif()

# ----------------------------------------------------------------------------
# Fonction qui crée un exécutable pour une dimension donnée
# ----------------------------------------------------------------------------
set(SPG_SOURCES
  src/main.cpp
  src/Particles.cpp
  src/Geometry.cpp
  src/Neighbors.cpp
  src/Solver.cpp
  src/VtkWriter.cpp
  src/RKShape.cpp
  src/Smoothing.cpp
  src/Elasticity.cpp
)

# Options communes (dimension, Eigen, OpenMP, avertissements)
function(spg_setup target dim)
  target_compile_definitions(${target} PRIVATE SPG_DIM=${dim})
  target_include_directories(${target} PRIVATE src)
  target_link_libraries(${target} PRIVATE Eigen3::Eigen)
  if(SPG_OPENMP_OK)
    target_link_libraries(${target} PRIVATE OpenMP::OpenMP_CXX)
    target_compile_definitions(${target} PRIVATE SPG_HAS_OPENMP=1)
  endif()
  if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
    target_compile_options(${target} PRIVATE -Wall -Wextra)
  endif()
endfunction()

# Tests unitaires (sans interface graphique) : ctest --test-dir build
enable_testing()
# Un exécutable de test = un fichier tests/<nom>.cpp, compilé en 2D et en 3D
function(spg_add_test name source dim)
  add_executable(${name} ${source} src/Particles.cpp src/Geometry.cpp
                 src/Neighbors.cpp src/RKShape.cpp src/Smoothing.cpp
                 src/Elasticity.cpp)
  spg_setup(${name} ${dim})
  add_test(NAME ${name} COMMAND ${name})
endfunction()

function(spg_add_executable name dim)
  add_executable(${name} ${SPG_SOURCES})
  target_compile_definitions(${name} PRIVATE SPG_DIM=${dim})
  target_include_directories(${name} PRIVATE src)
  target_link_libraries(${name} PRIVATE polyscope Eigen3::Eigen)
  if(SPG_OPENMP_OK)
    target_link_libraries(${name} PRIVATE OpenMP::OpenMP_CXX)
    target_compile_definitions(${name} PRIVATE SPG_HAS_OPENMP=1)
  endif()
  if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
    target_compile_options(${name} PRIVATE -Wall -Wextra)
  endif()
endfunction()

if(SPG_DIM STREQUAL "2" OR SPG_DIM STREQUAL "both")
  spg_add_executable(spg2d 2)
  spg_add_test(test_rk_2d tests/test_rk.cpp 2)
  spg_add_test(test_smoothing_2d tests/test_smoothing.cpp 2)
  spg_add_test(test_elasticity_2d tests/test_elasticity.cpp 2)
endif()
if(SPG_DIM STREQUAL "3" OR SPG_DIM STREQUAL "both")
  spg_add_executable(spg3d 3)
  spg_add_test(test_rk_3d tests/test_rk.cpp 3)
  spg_add_test(test_smoothing_3d tests/test_smoothing.cpp 3)
  spg_add_test(test_elasticity_3d tests/test_elasticity.cpp 3)
endif()
