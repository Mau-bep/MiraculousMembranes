cmake_minimum_required(VERSION 3.10.0)

project(geometric-flow)

# CMake >= 4.0 refuses cmake_minimum_required(VERSION < 3.5), which polyscope
# and its glfw/glad/imgui/stb/glm still declare. This makes it configure them
# with the policies of 3.5; older CMake versions do not read the variable.
set(CMAKE_POLICY_VERSION_MINIMUM 3.5)



### Configure output locations
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)


# Eigen >= 3.4 is required (geometry-central's additions use Eigen::Vector<>).
# By default the copy in deps/eigen-3.4.0 is used, so results do not depend on
# the Eigen of the machine; -DMM_USE_SYSTEM_EIGEN=ON picks the system Eigen3.
option(MM_USE_SYSTEM_EIGEN "Use the system Eigen3 (>= 3.4) instead of deps/eigen-3.4.0" OFF)
if(MM_USE_SYSTEM_EIGEN)
  find_package(Eigen3 3.4 REQUIRED)
else()
  set(EIGEN3_INCLUDE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/eigen-3.4.0")
  # geometry-central reuses an existing Eigen3::Eigen target
  add_library(Eigen3::Eigen INTERFACE IMPORTED)
  set_target_properties(Eigen3::Eigen PROPERTIES INTERFACE_INCLUDE_DIRECTORIES "${EIGEN3_INCLUDE_DIR}")
endif()
message(STATUS "Eigen include directory: ${EIGEN3_INCLUDE_DIR}")

include_directories(${EIGEN3_INCLUDE_DIR})
# Print the build type
# set(CMAKE_BUILD_TYPE "Debug")
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Choose the type of build, options are: Debug Release" FORCE)
endif()
message(STATUS "cmake build type: ${CMAKE_BUILD_TYPE}")

### Configure the compiler
# This is a basic, decent setup that should do something sane on most compilers

if ("${CMAKE_CXX_COMPILER_ID}" MATCHES "Clang" OR "${CMAKE_CXX_COMPILER_ID}" STREQUAL "GNU")

  # using Clang (linux or apple) or GCC
  message("Using clang/gcc compiler flags")
  # -ffp-contract=off: no fused multiply-adds, so the rounding of a formula does
  # not depend on what the compiler inlines. Refactors (and later threaded
  # versions) can then be checked bit for bit (Test_exactness). geometry-central,
  # which compiles core/src/geometry.cpp, inherits these flags.
  SET(BASE_CXX_FLAGS "-std=c++11 -Wall -Wextra -ffp-contract=off")
  SET(DISABLED_WARNINGS " -Wno-unused-parameter -Wno-unused-variable -Wno-unused-function -Wno-deprecated-declarations -Wno-missing-braces -Wno-unused-private-field")
  SET(TRACE_INCLUDES " -H -Wno-error=unused-command-line-argument")

  if ("${CMAKE_CXX_COMPILER_ID}" MATCHES "Clang")
    message("Setting clang-specific options")
    SET(BASE_CXX_FLAGS "${BASE_CXX_FLAGS} -ferror-limit=3 -fcolor-diagnostics")
    SET(CMAKE_CXX_FLAGS_DEBUG          "-g3 -fsanitize=address -fno-limit-debug-info")
  elseif ("${CMAKE_CXX_COMPILER_ID}" STREQUAL "GNU")
    message("Setting gcc-specific options")
    SET(BASE_CXX_FLAGS "${BASE_CXX_FLAGS} -fmax-errors=5")
    SET(CMAKE_CXX_FLAGS_DEBUG          "-g3")
    SET(DISABLED_WARNINGS "${DISABLED_WARNINGS} -Wno-maybe-uninitialized -Wno-format-zero-length -Wno-unused-but-set-parameter -Wno-unused-but-set-variable")
  endif()
  
  SET(CMAKE_CXX_FLAGS "${BASE_CXX_FLAGS} ${DISABLED_WARNINGS}")
  
  # https://gitlab.kitware.com/cmake/cmake/-/issues/22484
  include(CheckCXXCompilerFlag)
  unset(COMPILER_SUPPORTS_MARCH_NATIVE CACHE)
  CHECK_CXX_COMPILER_FLAG(-march=native COMPILER_SUPPORTS_MARCH_NATIVE)
  if(COMPILER_SUPPORTS_MARCH_NATIVE)
    SET(CMAKE_CXX_FLAGS_RELEASE        "-O3 -march=native -DNDEBUG")
  else()
    SET(CMAKE_CXX_FLAGS_RELEASE        "-O3 -mcpu=apple-m1 -DNDEBUG") # Apple M1
  endif()

elseif ("${CMAKE_CXX_COMPILER_ID}" STREQUAL "MSVC")
  # using Visual Studio C++
  message("Using Visual Studio compiler flags")
  set(BASE_CXX_FLAGS "${BASE_CXX_FLAGS} /W4")
  set(BASE_CXX_FLAGS "${BASE_CXX_FLAGS} /MP") # parallel build
  SET(DISABLED_WARNINGS "${DISABLED_WARNINGS} /wd\"4267\"")  # ignore conversion to smaller type (fires more aggressively than the gcc version, which is annoying)
  SET(DISABLED_WARNINGS "${DISABLED_WARNINGS} /wd\"4244\"")  # ignore conversion to smaller type (fires more aggressively than the gcc version, which is annoying)
  SET(DISABLED_WARNINGS "${DISABLED_WARNINGS} /wd\"4305\"")  # ignore truncation on initialization
  SET(CMAKE_CXX_FLAGS "${BASE_CXX_FLAGS} ${DISABLED_WARNINGS}")
  set(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE} /MD")
  set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} /MDd")

  # add_definitions(-std=c++17)
  add_definitions(/D "_CRT_SECURE_NO_WARNINGS")
  add_definitions(-DNOMINMAX)
  add_definitions(-D_USE_MATH_DEFINES)
else()
  # unrecognized
  message( FATAL_ERROR "Unrecognized compiler [${CMAKE_CXX_COMPILER_ID}]" )
endif()

# Lets add the openMP







# Edit files to build here.
set(SRCS 
  legacy/main.cpp
  src/Beads.cpp
  src/MembraneSolver.cpp
  src/MembraneSolver_implicit.cpp
  ../../utils/src/colormap.cpp
)



set(SRCScluster 
  src/main_cluster.cpp  
  src/SimConfig.cpp
  src/RemeshMonitor.cpp
  src/ConvergenceMonitor.cpp
  src/Energy_Handler.cpp
  src/MembraneSolver.cpp
  src/Beads.cpp
  src/Interaction.cpp
  ../../utils/src/colormap.cpp
  src/BeadGeometry.cpp
  # src/NormalNLP.cpp   (needs Ipopt + HSL, no longer bundled in deps/)
  # src/ShapeNLP.cpp
)
set(SRCSprocessing 
  src/Post_processing.cpp  
  src/Energy_Handler.cpp
  src/MembraneSolver.cpp
  src/Beads.cpp
  src/Interaction.cpp
  ../../utils/src/colormap.cpp
      src/BeadGeometry.cpp
)

set(SRCSvisualize 
  src/main_visualize.cpp  
  src/SimConfig.cpp
  src/Energy_Handler.cpp
  src/MembraneSolver.cpp
  src/Beads.cpp
  src/Interaction.cpp
  ../../utils/src/colormap.cpp
      src/BeadGeometry.cpp
)

set(SRCSmainpreserv 
  legacy/main_preserving_mean_curv.cpp
  src/MembraneSolver.cpp
  src/Beads.cpp
  src/Interaction.cpp
  ../../utils/src/colormap.cpp
      src/BeadGeometry.cpp
)

# set(SRCSclusterbeads 
#  src/main_cluster_bead.cpp
#  src/MembraneSolver.cpp
#  src/Beads.cpp
#  ../../utils/src/colormap.cpp
# )

# set(SRCSclusterpulling 
#   src/main_cluster_bead_pulling.cpp  
#   src/MembraneSolver.cpp
#   src/Beads.cpp
#   ../../utils/src/colormap.cpp
# )


# set(SRCSclusterpulling2 
#   src/main_pulling_two_beads.cpp  
#   src/MembraneSolver.cpp
#   src/Beads.cpp
#   ../../utils/src/colormap.cpp
# )



set(SRCSprocessingtube 
  src/Processing_tube.cpp  
  src/Energy_Handler.cpp
  src/MembraneSolver.cpp
  src/Beads.cpp
  src/Interaction.cpp
  ../../utils/src/colormap.cpp
      src/BeadGeometry.cpp
)

# set(SRCSclusterforcefield 
#  src/main_force_field.cpp
#  src/MembraneSolver.cpp
#  src/Beads.cpp
#  ../../utils/src/colormap.cpp
# )
# set(WindowSRCS 
#   src/Window.cpp

#   src/MembraneSolver.cpp
#   ../../utils/src/colormap.cpp
# )
# set(TEST_Grad_SRCS 
#   src/E_tests.cpp
#   # src/mean-curvature-flow.cpp
#   src/MembraneSolver.cpp
#   src/Beads.cpp
#   ../../utils/src/colormap.cpp
# )

set(TEST_hessian_SRCS
  src/main_test_hess.cpp
  src/MembraneSolver.cpp
  src/Beads.cpp
  src/Energy_Handler.cpp
  src/Interaction.cpp
  ../../utils/src/colormap.cpp
      src/BeadGeometry.cpp
)

set(TEST_Grad_th_SRCS 
  legacy/E_test_2.cpp
  src/MembraneSolver.cpp
  src/Beads.cpp
  src/Interaction.cpp
  ../../utils/src/colormap.cpp
      src/BeadGeometry.cpp
)

set(TEST_fan_SRCS 
  src/Test_fan_basic.cpp
  src/Energy_Handler.cpp
  src/MembraneSolver.cpp
  src/Beads.cpp
  src/Interaction.cpp
  ../../utils/src/colormap.cpp
      src/BeadGeometry.cpp
)


# set(TEST_SRCS
#   src/mean-curvature-flow.cpp
#   src/modified-mean-curvcature-flow.cpp
#   src/normal-flow.cpp
#   src/gauss-curvature-flow.cpp
#   src/willmore-flow.cpp
#   src/willmore-flow-2.cpp
#   src/willmore-flow-scho.cpp
#   src/membrane-flow.cpp
#   src/test-flow.cpp
# )

# geometry-central only uses SuiteSparse in its own solver classes
# (PositiveDefiniteSolver, SquareSolver, QR), which this project never calls
# (it solves with Eigen directly). Without this it silently links whatever
# SuiteSparse the machine has.
set(SUITESPARSE OFF CACHE BOOL "Let geometry-central use SuiteSparse")
add_subdirectory(../../deps/geometry-central deps/geometry-central)
add_subdirectory(../../deps/polyscope deps/polyscope)

# nlohmann/json (header only, kept in deps/) reads the input files
add_library(nlohmann_json INTERFACE)
target_include_directories(nlohmann_json INTERFACE "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/nlohmann_json/include")




find_package(OpenMP REQUIRED)
if(OPENMP_FOUND)
message("OPENMP FOUND")
set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS} -I/opt/local/include/")
set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} ${OpenMP_EXE_LINKER_FLAGS}")
endif()





# # Change the executable name by changing "main" in the lines below.
# Old viewer, uses the removed arcsim library (source in legacy/main.cpp)
# add_executable(main "${SRCS}")
# set_property(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} PROPERTY VS_STARTUP_PROJECT main)
# target_include_directories(main PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include/")
# target_include_directories(main PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../utils/include")
# target_include_directories(main PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps")
# add the args.hxx project which we use for command line args
# target_include_directories(main PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/polyscope/deps/args")

# find_package(EigenRand REQUIRED)

# target_link_libraries(main PUBLIC geometry-central polyscope arcsim nlohmann_json)


add_executable(main_cluster "${SRCScluster}")
set_property(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} PROPERTY VS_STARTUP_PROJECT main_cluster)
target_include_directories(main_cluster PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include/")

target_include_directories(main_cluster PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../utils/include")
target_include_directories(main_cluster PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps")

# target_include_directories(main_cluster PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/EigenRand/")
# add the args.hxx project which we use for command line args
target_include_directories(main_cluster PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/polyscope/deps/args")

target_include_directories(main_cluster PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/")

add_library(EigenRand INTERFACE)
target_include_directories(EigenRand INTERFACE "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/EigenRand-0.5.1/")


# main_cluster uses no viewer code: without polyscope it builds faster and needs no OpenGL/X11
target_link_libraries(main_cluster PUBLIC geometry-central EigenRand nlohmann_json)


add_executable(PostProcessing "${SRCSprocessing}")
set_property(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} PROPERTY VS_STARTUP_PROJECT PostProcessing)
target_include_directories(PostProcessing PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include/")

target_include_directories(PostProcessing PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../utils/include")
target_include_directories(PostProcessing PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps")

# target_include_directories(main_cluster PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/EigenRand/")
# add the args.hxx project which we use for command line args
target_include_directories(PostProcessing PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/polyscope/deps/args")

target_include_directories(PostProcessing PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/")


target_link_libraries(PostProcessing PUBLIC geometry-central polyscope EigenRand nlohmann_json)


# add_executable(Post_processing "${SRCSprocessing}")
# set_property(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} PROPERTY VS_STARTUP_PROJECT Post_processing)
# target_include_directories(Post_processing PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include/")
# target_include_directories(Post_processing PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/src_arcsim/")

# target_include_directories(Post_processing PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../utils/include")
# target_include_directories(Post_processing PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps")

# # add the args.hxx project which we use for command line args
# target_include_directories(Post_processing PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/polyscope/deps/args")
# target_include_directories(Post_processing PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/include/")
# target_include_directories(Post_processing PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/")
# # target_include_directories(Post_processing PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/libarcsim/include")
# link_directories("${CMAKE_CURRENT_SOURCE_DIR}/../../deps/lib")
# link_directories("${CMAKE_CURRENT_SOURCE_DIR}/../../deps/include")

# target_link_libraries(Post_processing PUBLIC geometry-central polyscope)




add_executable(main_visualize "${SRCSvisualize}")
set_property(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} PROPERTY VS_STARTUP_PROJECT main_visualize)
target_include_directories(main_visualize PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include/")

target_include_directories(main_visualize PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../utils/include")
target_include_directories(main_visualize PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps")

# add the args.hxx project which we use for command line args
target_include_directories(main_visualize PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/polyscope/deps/args")


target_link_libraries(main_visualize PUBLIC geometry-central polyscope nlohmann_json)


# Uses the legacy MembraneSolver API (see legacy/), disabled
# add_executable(main_preserving_mean_curv "${SRCSmainpreserv}")
# set_property(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} PROPERTY VS_STARTUP_PROJECT main_preserving_mean_curv)
# target_include_directories(main_preserving_mean_curv PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include/")
# target_include_directories(main_preserving_mean_curv PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../utils/include")
# # add the args.hxx project which we use for command line args
# target_include_directories(main_preserving_mean_curv PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/polyscope/deps/args")
# target_link_libraries(main_preserving_mean_curv PUBLIC geometry-central polyscope)



# add_executable(main_cluster_pulling "${SRCSclusterpulling}")
# set_property(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} PROPERTY VS_STARTUP_PROJECT main_cluster_pulling)
# target_include_directories(main_cluster_pulling PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include/")
# target_include_directories(main_cluster_pulling PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/src_arcsim/")

# target_include_directories(main_cluster_pulling PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../utils/include")
# target_include_directories(main_cluster_pulling PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps")
# target_include_directories(main_cluster_pulling PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/polyscope/deps/args")

# target_include_directories(main_cluster_pulling PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/libarcsim/include")

# target_link_libraries(main_cluster_pulling PUBLIC geometry-central polyscope arcsim)


# add_executable(main_cluster_pulling_beads "${SRCSclusterpulling2}")
# set_property(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} PROPERTY VS_STARTUP_PROJECT main_cluster_pulling_beads)
# target_include_directories(main_cluster_pulling_beads PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include/")
# target_include_directories(main_cluster_pulling_beads PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/src_arcsim/")

# target_include_directories(main_cluster_pulling_beads PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../utils/include")
# target_include_directories(main_cluster_pulling_beads PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps")

# # add the args.hxx project which we use for command line args
# target_include_directories(main_cluster_pulling_beads PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/polyscope/deps/args")

# target_include_directories(main_cluster_pulling_beads PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/libarcsim/include")

# target_link_libraries(main_cluster_pulling_beads PUBLIC geometry-central polyscope arcsim)



# add_executable(main_cluster_field "${SRCSclusterforcefield}")
# set_property(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} PROPERTY VS_STARTUP_PROJECT main_cluster_field)
# target_include_directories(main_cluster_field PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include/")
# target_include_directories(main_cluster_field PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../utils/include")
# target_include_directories(main_cluster_field PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/src_arcsim/")
# target_include_directories(main_cluster_field PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps")
# # add the args.hxx project which we use for command line args
# target_include_directories(main_cluster_field PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/polyscope/deps/args")
# target_include_directories(main_cluster_field PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/libarcsim/include")
# target_link_libraries(main_cluster_field PUBLIC geometry-central polyscope arcsim)




add_executable(Processing_tube "${SRCSprocessingtube}")
set_property(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} PROPERTY VS_STARTUP_PROJECT Processing_tube)
target_include_directories(Processing_tube PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include/")
# target_include_directories(Post_processing PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/src_arcsim/")

target_include_directories(Processing_tube PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../utils/include")
target_include_directories(Processing_tube PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps")

# add the args.hxx project which we use for command line args
target_include_directories(Processing_tube PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/polyscope/deps/args")

# target_include_directories(Post_processing PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/libarcsim/include")

target_link_libraries(Processing_tube PUBLIC geometry-central polyscope)

















# add_executable(mainbunny "${SRCSfun}")
# set_property(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} PROPERTY VS_STARTUP_PROJECT main)
# target_include_directories(mainbunny PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include/")
# target_include_directories(mainbunny PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../utils/include")
# # add the args.hxx project which we use for command line args
# target_include_directories(mainbunny PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/polyscope/deps/args")
# target_link_libraries(mainbunny geometry-central polyscope)

# add_executable(Window "${WindowSRCS}")
# set_property(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} PROPERTY VS_STARTUP_PROJECT Window)
# target_include_directories(Window PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include/")
# target_include_directories(Window PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../utils/include")
# # add the args.hxx project which we use for command line args
# target_include_directories(Window PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/polyscope/deps/args")
# target_link_libraries(Window geometry-central polyscope)


# add_executable(Grad_tests "${TEST_Grad_SRCS}")
# set_property(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} PROPERTY VS_STARTUP_PROJECT Grad_tests)
# target_include_directories(Grad_tests PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include/")
# target_include_directories(Grad_tests PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../utils/include")
# # add the args.hxx project which we use for command line args
# target_include_directories(Grad_tests PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/polyscope/deps/args")
# target_link_libraries(Grad_tests geometry-central polyscope)


# Uses the legacy MembraneSolver API (see legacy/), disabled
# add_executable(Grad_tests_th "${TEST_Grad_th_SRCS}")
# set_property(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} PROPERTY VS_STARTUP_PROJECT Grad_tests_th)
# target_include_directories(Grad_tests_th PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include/")
# target_include_directories(Grad_tests_th PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../utils/include")
# target_include_directories(Grad_tests_th PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/src_arcsim/")

# target_include_directories(Grad_tests_th PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps")
# add the args.hxx project which we use for command line args
# target_include_directories(Grad_tests_th PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/polyscope/deps/args")
# target_include_directories(Grad_tests_th PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/libarcsim/include")

# target_link_libraries(Grad_tests_th PUBLIC geometry-central polyscope arcsim)


add_executable(Test_hessian "${TEST_hessian_SRCS}")
set_property(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} PROPERTY VS_STARTUP_PROJECT Test_hessian)
target_include_directories(Test_hessian PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include/")
target_include_directories(Test_hessian PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../utils/include")

target_include_directories(Test_hessian PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps")
# add the args.hxx project which we use for command line args
target_include_directories(Test_hessian PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/polyscope/deps/args")

target_link_libraries(Test_hessian PUBLIC geometry-central polyscope)


add_executable(Test_fan "${TEST_fan_SRCS}")
set_property(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR} PROPERTY VS_STARTUP_PROJECT Test_fan)
target_include_directories(Test_fan PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include/")

target_include_directories(Test_fan PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../utils/include")
# add the args.hxx project which we use for command line args
target_include_directories(Test_fan PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/polyscope/deps/args")


target_link_libraries(Test_fan geometry-central polyscope)


# TEST_fan_SRCS

# add_executable(test-flow "${TEST_SRCS}")
# target_include_directories(test-flow PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include/")
# target_link_libraries(test-flow geometry-central polyscope gtest)























  # src/mean-curvature-flow.cpp
  # src/modified-mean-curvature-flow.cpp
  # src/normal-flow.cpp
  # src/gauss-curvature-flow.cpp
  # src/willmore-flow.cpp
  # src/willmore-flow-2.cpp
  # src/willmore-flow-scho.cpp
  # src/membrane-flow.cpp

# Checks for the "quality" adaptive remeshing monitor
add_executable(Test_remesh_monitor src/Test_remesh_monitor.cpp src/RemeshMonitor.cpp)
target_include_directories(Test_remesh_monitor PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include/")
target_link_libraries(Test_remesh_monitor geometry-central)

# Checks for the isotropic remesher (edge lengths in [size_min, size_max], Delaunay)
add_executable(Test_isotropic_remesh src/Test_isotropic_remesh.cpp src/RemeshMonitor.cpp)
target_include_directories(Test_isotropic_remesh PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include/")
target_link_libraries(Test_isotropic_remesh geometry-central)

# Finite-difference and exactness checks of the Plane_adhesion interaction
add_executable(Test_plane_adhesion src/Test_plane_adhesion.cpp src/Interaction.cpp src/Beads.cpp src/BeadGeometry.cpp)
target_include_directories(Test_plane_adhesion PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include/")
target_link_libraries(Test_plane_adhesion geometry-central)

# Finite-difference checks of the Shifted_LJ bead-bead bond
add_executable(Test_bond_shifted_LJ src/Test_bond_shifted_LJ.cpp src/Interaction.cpp src/Beads.cpp src/BeadGeometry.cpp)
target_include_directories(Test_bond_shifted_LJ PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include/")
target_link_libraries(Test_bond_shifted_LJ geometry-central)

# Weight and finite-difference checks of the Adhesion shell exponent (shell_power)
add_executable(Test_shell_power src/Test_shell_power.cpp src/Interaction.cpp src/Beads.cpp src/BeadGeometry.cpp)
target_include_directories(Test_shell_power PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include/")
target_link_libraries(Test_shell_power geometry-central)

# Checks for the Normal constraint of a bead (planar membranes): projected force and moves
add_executable(Test_bead_normal src/Test_bead_normal.cpp src/Interaction.cpp src/Beads.cpp src/BeadGeometry.cpp)
target_include_directories(Test_bead_normal PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include/")
target_link_libraries(Test_bead_normal geometry-central)

# Weight and finite-difference checks of the Frenkel, LJ and Morse profiles of the Adhesion weight (shell_profile)
add_executable(Test_shell_profile src/Test_shell_profile.cpp src/Interaction.cpp src/Beads.cpp src/BeadGeometry.cpp)
target_include_directories(Test_shell_profile PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include/")
target_link_libraries(Test_shell_profile geometry-central)

# Weight and finite-difference checks of the Adhesion angular patch (patch_angle, patch_width, patch_axis)
add_executable(Test_patch_adhesion src/Test_patch_adhesion.cpp src/Interaction.cpp src/Beads.cpp src/BeadGeometry.cpp)
target_include_directories(Test_patch_adhesion PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include/")
target_link_libraries(Test_patch_adhesion geometry-central)

# Energies and forces of perturbed states in hexfloat: a refactor that keeps the
# results bit-identical gives a byte-identical dump
set(SRCSexactness ${SRCScluster})
list(REMOVE_ITEM SRCSexactness src/main_cluster.cpp)
add_executable(Test_exactness src/Test_exactness.cpp ${SRCSexactness})
target_include_directories(Test_exactness PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include/"
  "${CMAKE_CURRENT_SOURCE_DIR}/../../utils/include"
  "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/")
target_link_libraries(Test_exactness geometry-central EigenRand nlohmann_json)

# The Coverage energy of a bead inside the closed membrane ("outside": -1): selection, mirror symmetry, forces against finite differences
add_executable(Test_coverage_inside src/Test_coverage_inside.cpp ${SRCSexactness})
target_include_directories(Test_coverage_inside PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include/"
  "${CMAKE_CURRENT_SOURCE_DIR}/../../utils/include"
  "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/")
target_link_libraries(Test_coverage_inside geometry-central EigenRand nlohmann_json)

# The Bilayer energy (reduced area difference of the bilayer-coupling model): da of spheroids, forces against finite differences
add_executable(Test_bilayer src/Test_bilayer.cpp ${SRCSexactness})
target_include_directories(Test_bilayer PUBLIC "${CMAKE_CURRENT_SOURCE_DIR}/include/"
  "${CMAKE_CURRENT_SOURCE_DIR}/../../utils/include"
  "${CMAKE_CURRENT_SOURCE_DIR}/../../deps/")
target_link_libraries(Test_bilayer geometry-central EigenRand nlohmann_json)
