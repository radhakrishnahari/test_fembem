# Main CMakeLists.txt cmake file for hmat-comparison test project
#

cmake_minimum_required(VERSION 2.8.12)

# Set CMAKE_BUILD_TYPE to Release by default.
# Must be done before calling project()
if(CMAKE_BUILD_TYPE MATCHES "^CMAKE_BUILD_TYPE$")
    set(CMAKE_BUILD_TYPE "Release" CACHE STRING "Choose the type of build, options are: None(CMAKE_C_FLAGS used) Debug Release RelWithDebInfo MinSizeRel." FORCE)
    set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "" Release Debug RelWithDebInfo MinSizeRel)
endif()

project(test_fembem C CXX Fortran)
string(TOUPPER ${PROJECT_NAME} PROJECT_NAME_UPPER)
list(APPEND CMAKE_MODULE_PATH "${PROJECT_SOURCE_DIR}/CMake")
include_directories(${PROJECT_BINARY_DIR};${PROJECT_SOURCE_DIR}/include)
add_definitions(-DHAVE_CONFIG_H)
add_definitions(-D_GNU_SOURCE)
#On windows to supress some very verbose compiler warnings
if (MSVC)
    add_definitions(-D_CRT_SECURE_NO_WARNINGS)
endif (MSVC)

# ============================
# Version & Subversion | Git
# ============================
include(GitVersion)
git_version(TEST_FEMBEM 0.1)
message(STATUS "Current revision is ${TEST_FEMBEM_VERSION}")

# ============================
# Installation paths
# ============================
# Offer the user the choice of overriding the installation directories
set(INSTALL_BIN_DIR bin CACHE PATH "Installation directory for executables")

# Make relative paths absolute (needed later on)
if(NOT IS_ABSOLUTE "${INSTALL_BIN_DIR}")
  set(INSTALL_BIN_DIR "${CMAKE_INSTALL_PREFIX}/${INSTALL_BIN_DIR}")
endif()

# ============================
# MPI
# ============================
if (NOT TARGET MPI::MPI_C)
  include(IntelMPI)
  find_package(MPI REQUIRED)
endif()

# ========================
# C
# ========================
include(CheckIncludeFile)
CHECK_INCLUDE_FILE("sys/time.h" HAVE_SYS_TIME_H)
CHECK_INCLUDE_FILE("time.h" HAVE_TIME_H)
CHECK_INCLUDE_FILE("stdint.h" HAVE_STDINT_H)
CHECK_INCLUDE_FILE("sys/types.h" HAVE_SYS_TYPES_H)
CHECK_INCLUDE_FILE("sys/resource.h" HAVE_SYS_RESOURCE_H)
CHECK_INCLUDE_FILE("mach/mach_time.h" HAVE_MACH_MACH_TIME_H)

# ========================
# SYSTEM & EXTERNAL LIBS
# ========================
include(CheckLibraryExists)
CHECK_LIBRARY_EXISTS("m" sqrt "" HAVE_LIBM)
if(HAVE_LIBM)
    set(EXTRA_LIBS m;${EXTRA_LIBS})
    set(CMAKE_REQUIRED_LIBRARIES m;${CMAKE_REQUIRED_LIBRARIES})
endif()
CHECK_LIBRARY_EXISTS("rt" clock_gettime "" HAVE_LIBRT)
if(HAVE_LIBRT)
    set(CMAKE_REQUIRED_LIBRARIES rt;${CMAKE_REQUIRED_LIBRARIES})
    set(RT_LIBRARY rt)
endif()

# ========================
# OpenMP
# ========================
find_package(OpenMP)
if(OPENMP_FOUND)
    set(CMAKE_C_FLAGS "${OpenMP_C_FLAGS} ${CMAKE_C_FLAGS}")
    set(CMAKE_CXX_FLAGS "${OpenMP_CXX_FLAGS} ${CMAKE_CXX_FLAGS}")
endif()

# ========================
# MKL
# ========================
find_package(MKL)
if(MKL_FOUND)
  set(CMAKE_C_FLAGS "${MKL_COMPILER_FLAGS} ${CMAKE_C_FLAGS}")
  set(CMAKE_CXX_FLAGS "${MKL_COMPILER_FLAGS} ${CMAKE_CXX_FLAGS}")
  set(CBLAS_INCLUDE_DIR ${MKL_INCLUDE_DIRS})
endif()

# ========================
# COMPOSYX
# ========================
# compile your example
option(COMPOSYX_ENABLE "Use Composyx" OFF)
if (COMPOSYX_ENABLE)


if ( NOT TARGET COMPOSYX::composyx )
  find_package(PkgConfig REQUIRED)
  pkg_search_module(ZSTD REQUIRED IMPORTED_TARGET libzstd)
  find_package(composyx REQUIRED)
  if(composyx_FOUND)
    message(STATUS "Found composyx")
    set(HAVE_COMPOSYX TRUE)
    set(CMAKE_CXX_STANDARD 20)
    set(CMAKE_CXX_STANDARD_REQUIRED ON)
    #set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -std=c++20")
  endif(composyx_FOUND)
else(NOT TARGET COMPOSYX::composyx)
  set(HAVE_COMPOSYX TRUE)
    message(STATUS "Found composyx")
endif(NOT TARGET COMPOSYX::composyx)
endif(COMPOSYX_ENABLE)

# ========================
# CHAMELEON
# (Look for it before hmat so it defines h-mat first if included)
# ========================
option(CHAMELEON_ENABLE "Use Chameleon" OFF)
if (CHAMELEON_ENABLE)
  if ( NOT TARGET CHAMELEON::chameleon )
    find_package(CHAMELEON REQUIRED)
    if(CHAMELEON_FOUND)
      set(HAVE_CHAMELEON TRUE)
      message(STATUS "Found Chameleon")
    endif(CHAMELEON_FOUND)
  else(NOT TARGET CHAMELEON::chameleon)
    set(HAVE_CHAMELEON TRUE)
    message(STATUS "Found Chameleon")
  endif(NOT TARGET CHAMELEON::chameleon)
endif(CHAMELEON_ENABLE)

# ========================
# HMAT
# ========================
option(HMAT_ENABLE "Use Hmat" OFF)
if (HMAT_ENABLE)
  if ( NOT TARGET HMAT::hmat )
    find_package(HMAT REQUIRED)
    if(HMAT_FOUND)
    # set_target_properties(HMAT::hmat PROPERTIES
    #   INTERFACE_INCLUDE_DIRECTORIES "${HMAT_INCLUDE_DIRS}"
    #   INTERFACE_COMPILE_DEFINITIONS "${HMAT_DEFINITIONS}"
    #   INTERFACE_LINK_DIRECTORIES "${HMAT_LIBRARY_DIRS}"
    #   INTERFACE_LINK_LIBRARIES "hmat"
    #   )
      message( STATUS "HMAT: Found" )
      set(HAVE_HMAT TRUE)
    endif(HMAT_FOUND)
  else(NOT TARGET HMAT::hmat)
    set(HAVE_HMAT TRUE)
  endif(NOT TARGET HMAT::hmat)
endif(HMAT_ENABLE)

# ========================
# HLIBPRO
# ========================
option(HLIBPRO_ENABLE "Use HlibPro" OFF)
if (HLIBPRO_ENABLE)
  find_package(HLIBPRO REQUIRED)
  if(HLIBPRO_FOUND)
      set(HAVE_HLIBPRO TRUE)
      include_directories(${HLIBPRO_INCLUDE_DIRS})
  endif(HLIBPRO_FOUND)
endif(HLIBPRO_ENABLE)

# ========================
# Lib M
# ========================
find_library(M_LIBRARIES m)

# ========================
# Warning flags
# ========================
include(CheckCCompilerFlag)
check_c_compiler_flag("-Werror -Wall -Wno-unused-result -Wno-sign-compare" HAVE_GCC_WARNING_FLAGS)
if(HAVE_GCC_WARNING_FLAGS)
  SET(CMAKE_C_FLAGS "-Werror -Wall -Wno-unused-result -Wno-sign-compare  ${CMAKE_C_FLAGS}")
endif()

# ========================
# Configuration file
# ========================
configure_file("${PROJECT_SOURCE_DIR}/CMake/config.h.in" "${CMAKE_CURRENT_BINARY_DIR}/config.h" )

# ============================
# Generation of executables
# ============================
file(GLOB_RECURSE TEST_SOURCES RELATIVE ${PROJECT_SOURCE_DIR} src/*.c src/*cpp include/*.h)
add_executable(test_FEMBEM ${TEST_SOURCES})

if(HAVE_HMAT)
  target_link_libraries( test_FEMBEM PUBLIC HMAT::hmat )
endif()

if(HAVE_CHAMELEON)
  target_link_libraries( test_FEMBEM PUBLIC CHAMELEON::chameleon )
endif()

if(HLIBPRO_FOUND)
  target_link_libraries( test_FEMBEM PUBLIC ${HLIBPRO_LIBRARIES} )
endif(HLIBPRO_FOUND)

target_link_libraries(test_FEMBEM PUBLIC
  ${LAPACKE_LIBRARIES}
  MPI::MPI_C MPI::MPI_CXX)

if(MKL_FOUND)
    # The start-group/end-group flags must be at the end of the
    # link command line, so we must use target_link_libraries not, CMAKE_SHARED_XXX_FLAGS
    target_link_libraries(test_FEMBEM PUBLIC ${_LINK_PRIVATE} ${MKL_LINKER_FLAGS})
endif()
set_target_properties(test_FEMBEM PROPERTIES INSTALL_RPATH_USE_LINK_PATH True )

if ( M_LIBRARIES )
  target_link_libraries(test_FEMBEM PUBLIC ${M_LIBRARIES} )
endif()

if(composyx_FOUND)
  target_link_libraries(test_FEMBEM PUBLIC COMPOSYX::composyx)
endif()

# ========================
# INSTALL
# ========================
install(TARGETS test_FEMBEM RUNTIME DESTINATION "${INSTALL_BIN_DIR}" COMPONENT Runtime)

# To install, for example, MSVC runtime libraries:
include (InstallRequiredSystemLibraries)

# ========================
# CTEST
# ========================
enable_testing()
if(HMAT_FOUND)
  add_test(NAME BEMsolveH_Z COMMAND test_FEMBEM -nbpts 800 -z --hmat -solvehmat )
  add_test(NAME BEMgemvH_D COMMAND test_FEMBEM -nbpts 1000 -d --hmat -gemvhmat )
  add_test(NAME BEMinverseH_S COMMAND test_FEMBEM -nbpts 600 -s --hmat -inversehmat --nosym)
  add_test(NAME FEMsolveH_C COMMAND test_FEMBEM --fem -nbpts 2500 -c --hmat -solvehmat )
  add_test(NAME FEMgemvH_S COMMAND test_FEMBEM --fem -nbpts 4000 -s --hmat -gemvhmat )
  add_test(NAME FEMinverseH_Z COMMAND test_FEMBEM --fem -nbpts 1000 -z --hmat -inversehmat --nosym)
endif(HMAT_FOUND)
if(CHAMELEON_FOUND)
  add_test(NAME BEMgemvC_C COMMAND test_FEMBEM --bem -nbpts 1500 -c -gemvchameleon )
  add_test(NAME BEMgemvC_D COMMAND test_FEMBEM --bem -nbpts 1500 -d -gemvchameleon )
  add_test(NAME BEMsolveC_C COMMAND test_FEMBEM --bem -nbpts 800 -c -solvechameleon )
  add_test(NAME BEMsolvenoC_S COMMAND test_FEMBEM --bem -nbpts 1000 -s -solvechameleon --nosym)
  add_test(NAME BEMsolvenoC_Z COMMAND test_FEMBEM --bem -nbpts 900 -z -solvechameleon --nosym)
endif(CHAMELEON_FOUND)
if(HCHAMELEON_FOUND)
  add_test(NAME BEMsolvenoHC_S COMMAND test_FEMBEM  --bem -nbpts 4000 -s -solvehchameleon --nosym -check_result)
  add_test(NAME BEMsolvenoHC_D COMMAND test_FEMBEM  --bem -nbpts 3000 -d -solvehchameleon --nosym -check_result)
  add_test(NAME BEMsolvenoHC_C COMMAND test_FEMBEM  --bem -nbpts 2000 -c -solvehchameleon --nosym -check_result)
  add_test(NAME BEMsolvenoHC_Z COMMAND test_FEMBEM  --bem -nbpts 1500 -z -solvehchameleon --nosym -check_result)
endif(HCHAMELEON_FOUND)
if(HLIBPRO_FOUND)
  add_test(NAME BEMsolveHP_Z COMMAND test_FEMBEM -nbpts 800 -z -solvehlibpro )
  add_test(NAME BEMgemvHP_D COMMAND test_FEMBEM -nbpts 1000 -d -gemvhlibpro )
  add_test(NAME FEMsolveHP_C COMMAND test_FEMBEM --fem -nbpts 2500 -z -solvehlibpro )
  add_test(NAME FEMgemvHP_S COMMAND test_FEMBEM --fem -nbpts 4000 -d -gemvhlibpro )
endif(HLIBPRO_FOUND)

# ========================
# FINAL LOG
# ========================
include(FeatureSummary)
feature_summary(WHAT ALL)
