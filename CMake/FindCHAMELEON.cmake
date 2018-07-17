# - Find CHAMELEON installation.
# Try to find CHAMELEON using pkgconfig
# The following values are defined
#  CHAMELEON_FOUND        - True if CHAMELEON has been found
#  HAVE_CHAMELEON         - True if we have the lib and the header for chameleon
#  CHAMELEON_LIBRARIES    - name of the libraries passed to target_link_libraries()

find_package(PkgConfig)
pkg_check_modules (CHAMELEON chameleon)

if (CHAMELEON_FOUND)
    link_directories(${CHAMELEON_LIBRARY_DIRS})
    include_directories(${CHAMELEON_INCLUDE_DIRS})

    set(CMAKE_REQUIRED_LIBRARIES ${CHAMELEON_LDFLAGS};${CMAKE_REQUIRED_LIBRARIES})
    set(CMAKE_REQUIRED_INCLUDES ${CMAKE_REQUIRED_INCLUDES};${CHAMELEON_INCLUDE_DIRS})
    set(HAVE_CHAMELEON TRUE)
    include(CheckFunctionExists)
    check_function_exists("CHAMELEON_zbuild_Tile"       HAVE_CHAMELEON_ZBUILD_TILE)

endif()
