cmake_minimum_required(VERSION 3.26)

project(xfem)

include(ngsolve_addon.cmake)

set(SPACETIME_SANITY_CHECKS ON CACHE BOOL "use space-time sanity checks (abuses ngsolve's intrule nr)")

if(SKBUILD_PROJECT_VERSION)
  set(NGSXFEM_VERSION ${SKBUILD_PROJECT_VERSION})
else()
  set(NGSXFEM_VERSION "2.2.2609.dev0")
  file(WRITE ${CMAKE_CURRENT_SOURCE_DIR}/python/_version.py "__version__ = \"${NGSXFEM_VERSION}\"\n")
endif()

set(XFEM_INSTALL_DIR_PYTHON ${ADDON_INSTALL_DIR_PYTHON})
set(XFEM_INSTALL_DIR_INCLUDE ${XFEM_INSTALL_DIR_PYTHON}/xfem/include)
set(XFEM_INSTALL_DIR_RES ${ADDON_INSTALL_DIR_RES})

add_definitions(-DNGSXFEM_VERSION="${NGSXFEM_VERSION}")
message(STATUS "NGSXFEM_VERSION: ${NGSXFEM_VERSION}")

add_ngsolve_addon(xfem)

include(CTest)

add_subdirectory(python)
add_subdirectory(utils)
add_subdirectory(cutint)
add_subdirectory(xfem)
add_subdirectory(demos)
add_subdirectory(lsetcurving)
add_subdirectory(tests)
add_subdirectory(spacetime)

install(TARGETS xfem DESTINATION ${XFEM_INSTALL_DIR_PYTHON}/xfem)

# The bundled Algoim library (external_dependencies/algoim) is compiled into
# xfem_core; its license has to accompany binary distributions.
install(FILES external_dependencies/algoim/LICENSE external_dependencies/algoim/README.md
        DESTINATION ${XFEM_INSTALL_DIR_PYTHON}/xfem/third_party/algoim)

ngsolve_generate_stub_files(xfem)

# uninstall target
configure_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake_modules/cmake_uninstall.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/cmake_uninstall.cmake"
    IMMEDIATE @ONLY)
add_custom_target(uninstall_xfem
    COMMAND ${CMAKE_COMMAND} -P ${CMAKE_CURRENT_BINARY_DIR}/cmake_uninstall.cmake)
