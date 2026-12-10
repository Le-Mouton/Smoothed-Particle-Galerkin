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
find_package(Threads REQUIRED)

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

# toml++ (lecture des fichiers de cas, un seul en-tête), téléchargé automatiquement
FetchContent_Declare(
  tomlplusplus
  GIT_REPOSITORY https://github.com/marzer/tomlplusplus.git
  GIT_TAG        v3.4.0
  SYSTEM
)
FetchContent_MakeAvailable(tomlplusplus)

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
# Bibliothèque de calcul spg_core_<dim> (SANS interface graphique) : tout le
# solveur. L'interface, les outils et les tests sont liés dessus (le code n'est
# compilé qu'une fois par dimension).
# ----------------------------------------------------------------------------
set(SPG_CORE_SOURCES
  src/Particles.cpp
  src/Geometry.cpp
  src/Neighbors.cpp
  src/Solver.cpp
  src/Analyses.cpp
  src/SimThread.cpp
  src/Regions.cpp
  src/Tools.cpp
  src/VtkWriter.cpp
  src/RKShape.cpp
  src/Smoothing.cpp
  src/Elasticity.cpp
  src/Dynamics.cpp
  src/Plasticity.cpp
  src/VCI.cpp
  src/CaseParams.cpp
  src/Cases.cpp
  src/CaseIO.cpp
  src/Run.cpp
)

function(spg_add_core dim)
  set(lib spg_core_${dim}d)
  add_library(${lib} STATIC ${SPG_CORE_SOURCES})
  target_compile_definitions(${lib} PUBLIC SPG_DIM=${dim})
  target_include_directories(${lib} PUBLIC src)
  target_link_libraries(${lib} PUBLIC Eigen3::Eigen Threads::Threads PRIVATE tomlplusplus::tomlplusplus)
  # dossier des fichiers de cas livrés (solver/cases)
  target_compile_definitions(${lib} PRIVATE SPG_CASES_DIR_DEFAULT="${CMAKE_CURRENT_SOURCE_DIR}/cases")
  if(SPG_OPENMP_OK)
    target_link_libraries(${lib} PUBLIC OpenMP::OpenMP_CXX)
    target_compile_definitions(${lib} PUBLIC SPG_HAS_OPENMP=1)
  endif()
  if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
    target_compile_options(${lib} PRIVATE -Wall -Wextra)
  endif()
endfunction()

# Avertissements pour les exécutables
function(spg_warnings target)
  if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
    target_compile_options(${target} PRIVATE -Wall -Wextra)
  endif()
endfunction()

# Tests unitaires (sans interface graphique) : ctest --test-dir build/release
enable_testing()
# Un exécutable de test = un fichier tests/<nom>.cpp, compilé en 2D et en 3D
function(spg_add_test name source dim)
  add_executable(${name} ${source})
  target_link_libraries(${name} PRIVATE spg_core_${dim}d)
  spg_warnings(${name})
  add_test(NAME ${name} COMMAND ${name})
endfunction()

# Outils sans interface (barre de Taylor, coupe)
function(spg_add_tool name source dim)
  add_executable(${name} ${source})
  target_link_libraries(${name} PRIVATE spg_core_${dim}d)
  spg_warnings(${name})
endfunction()

# Interface graphique (Polyscope + ImGui)
function(spg_add_executable name dim)
  add_executable(${name} src/main.cpp src/gui/App.cpp src/gui/TabCase.cpp src/gui/TabSetup.cpp src/gui/TabRegions.cpp src/gui/TabTools.cpp
                         src/gui/TabRun.cpp src/gui/TabValidation.cpp src/gui/TabExplore.cpp src/gui/Capture.cpp)
  target_include_directories(${name} PRIVATE src)
  target_link_libraries(${name} PRIVATE spg_core_${dim}d polyscope)
  spg_warnings(${name})
endfunction()

if(SPG_DIM STREQUAL "2" OR SPG_DIM STREQUAL "both")
  spg_add_core(2)
  spg_add_executable(spg2d 2)
  spg_add_test(test_cases_2d tests/test_cases.cpp 2)
  spg_add_test(test_rk_2d tests/test_rk.cpp 2)
  spg_add_test(test_smoothing_2d tests/test_smoothing.cpp 2)
  spg_add_test(test_elasticity_2d tests/test_elasticity.cpp 2)
  spg_add_test(test_dynamics_2d tests/test_dynamics.cpp 2)
  spg_add_test(test_large_2d tests/test_large.cpp 2)
  spg_add_test(test_stability_2d tests/test_stability.cpp 2)
  spg_add_test(test_plasticity_2d tests/test_plasticity.cpp 2)
  spg_add_test(test_fracture_2d tests/test_fracture.cpp 2)
  spg_add_test(test_conduction_2d tests/test_conduction.cpp 2)
  spg_add_test(test_simthread_2d tests/test_simthread.cpp 2)
  spg_add_test(test_regions_2d tests/test_regions.cpp 2)
  spg_add_test(test_tools_2d tests/test_tools.cpp 2)
  spg_add_tool(spg_2d tools/spg_cli.cpp 2)
  # validation : rejoue tous les cas de solver/cases ayant des références (spg validate)
  add_test(NAME validation_2d COMMAND spg_2d validate --livres)
endif()
if(SPG_DIM STREQUAL "3" OR SPG_DIM STREQUAL "both")
  spg_add_core(3)
  spg_add_executable(spg3d 3)
  spg_add_test(test_cases_3d tests/test_cases.cpp 3)
  spg_add_test(test_rk_3d tests/test_rk.cpp 3)
  spg_add_test(test_smoothing_3d tests/test_smoothing.cpp 3)
  spg_add_test(test_elasticity_3d tests/test_elasticity.cpp 3)
  spg_add_test(test_dynamics_3d tests/test_dynamics.cpp 3)
  spg_add_test(test_large_3d tests/test_large.cpp 3)
  spg_add_test(test_stability_3d tests/test_stability.cpp 3)
  spg_add_test(test_plasticity_3d tests/test_plasticity.cpp 3)
  spg_add_test(test_fracture_3d tests/test_fracture.cpp 3)
  spg_add_test(test_conduction_3d tests/test_conduction.cpp 3)
  spg_add_test(test_simthread_3d tests/test_simthread.cpp 3)
  spg_add_test(test_regions_3d tests/test_regions.cpp 3)
  spg_add_test(test_tools_3d tests/test_tools.cpp 3)
  spg_add_tool(spg_3d tools/spg_cli.cpp 3)
  add_test(NAME validation_3d COMMAND spg_3d validate --livres)
endif()

# La commande « spg » : lance spg_3d ou spg_2d (voir tools/spg_launcher.cpp)
add_executable(spg tools/spg_launcher.cpp)
target_compile_definitions(spg PRIVATE SPG_CASES_DIR_DEFAULT="${CMAKE_CURRENT_SOURCE_DIR}/cases")
spg_warnings(spg)
