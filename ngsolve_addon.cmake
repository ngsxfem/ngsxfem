###############################################################################
# This file was taken from https://github.com/NGSolve/ngsolve-addon-template
# Make sure to check for updates regularly.
# Don't change anything here (unless you know what you are doing!)
###############################################################################
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
set(_NGSOLVE_ADDON_HELPER_DIR "${CMAKE_CURRENT_LIST_DIR}")

# Set default build type to RelWithDebInfo
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE "RelWithDebInfo" CACHE STRING "Build type" FORCE)
endif(NOT CMAKE_BUILD_TYPE)

# Find NGSolve and Netgen using python
if(CMAKE_VERSION VERSION_LESS "3.18")
  find_package(Python3 REQUIRED COMPONENTS Interpreter Development)
else()
  find_package(Python3 REQUIRED COMPONENTS Interpreter Development.Module)
endif()


set(Netgen_DIR "" CACHE PATH "Path to directory containing NetgenConfig.cmake")
set(NGSolve_DIR "" CACHE PATH "Path to directory containing NGSolveConfig.cmake")

execute_process(COMMAND ${Python3_EXECUTABLE} -m netgen.config OUTPUT_STRIP_TRAILING_WHITESPACE OUTPUT_VARIABLE Netgen_DIR)
execute_process(COMMAND ${Python3_EXECUTABLE} -m ngsolve.config OUTPUT_STRIP_TRAILING_WHITESPACE OUTPUT_VARIABLE NGSolve_DIR)

find_package(NGSolve CONFIG REQUIRED)

# With a stable ABI NGSolve, link python3.lib instead of python3xx.lib on Windows
set(NGSOLVE_ADDON_PYTHON_COMPONENT Module)
if(WIN32 AND NETGEN_PYTHON_STABLE_ABI)
  set(NGSOLVE_ADDON_PYTHON_COMPONENT SABIModule)
  find_package(Python3 REQUIRED COMPONENTS Development.SABIModule)
endif()

macro(add_ngsolve_addon module_name)
  # Create the module
  add_library(${module_name} SHARED ${ARGN})
  target_include_directories(${module_name} BEFORE PRIVATE $<TARGET_PROPERTY:ngsolve,INTERFACE_INCLUDE_DIRECTORIES>)
  target_link_libraries(${module_name} PUBLIC ngsolve Python3::${NGSOLVE_ADDON_PYTHON_COMPONENT})
  set_target_properties(${module_name} PROPERTIES PREFIX "" CXX_STANDARD 20)

  # Python does not recognize .dll (Windows) and .dylib (MacOS) file endings as modules
  if(WIN32)
    set_target_properties(${module_name} PROPERTIES SUFFIX ".pyd" )
  else(WIN32)
    set_target_properties(${module_name} PROPERTIES SUFFIX ".so")
  endif(WIN32)
endmacro()

execute_process(COMMAND ${Python3_EXECUTABLE} -c "import sys,sysconfig,os.path; print(os.path.relpath(sysconfig.get_path('platlib'), sys.prefix))"
  OUTPUT_STRIP_TRAILING_WHITESPACE OUTPUT_VARIABLE python3_library_dir
)

if(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)
  if(NETGEN_BUILD_FOR_CONDA)
    # Netgen is assumed to be installed as python package
    # Set install prefix to user-base if a user site is available, sys.prefix otherwise
    execute_process(COMMAND ${Python3_EXECUTABLE} -c "import sys; print(sys.prefix)"
      OUTPUT_STRIP_TRAILING_WHITESPACE OUTPUT_VARIABLE install_prefix
    )
    execute_process(COMMAND ${Python3_EXECUTABLE} -m site --user-base
      OUTPUT_STRIP_TRAILING_WHITESPACE OUTPUT_VARIABLE user_base RESULT_VARIABLE ret
    )
    if (ret EQUAL 0)
      set(install_prefix ${user_base})
    endif()
    set(CMAKE_INSTALL_PREFIX ${install_prefix} CACHE PATH "Install dir" FORCE)
  else()
    # Netgen is self-compiled -> install into Netgen directory
    set(CMAKE_INSTALL_PREFIX ${NETGEN_DIR} CACHE PATH "Install prefix" FORCE)
  endif()
  set(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT OFF)
endif(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)

if(SKBUILD_PLATLIB_DIR)
  set(ADDON_INSTALL_DIR_PYTHON ${SKBUILD_PLATLIB_DIR})
  set(ADDON_INSTALL_DIR_BIN ${SKBUILD_DATA_DIR}/bin)
  set(ADDON_INSTALL_DIR_INCLUDE ${SKBUILD_DATA_DIR}/include)
  set(ADDON_INSTALL_DIR_LIB ${SKBUILD_DATA_DIR}/lib)
  set(ADDON_INSTALL_DIR_RES ${SKBUILD_DATA_DIR}/share)
  set(ADDON_INSTALL_DIR_CMAKE ${SKBUILD_DATA_DIR}/lib/cmake)
  set(stubgen_working_dir ${SKBUILD_PLATLIB_DIR})
elseif(NETGEN_BUILD_FOR_CONDA)
  set(stubgen_working_dir ${CMAKE_INSTALL_PREFIX}/${python3_library_dir})
  set(ADDON_INSTALL_DIR_PYTHON ${python3_library_dir})
  set(ADDON_INSTALL_DIR_BIN bin)
  set(ADDON_INSTALL_DIR_INCLUDE include)
  set(ADDON_INSTALL_DIR_LIB lib)
  set(ADDON_INSTALL_DIR_RES share)
  set(ADDON_INSTALL_DIR_CMAKE lib/cmake)
else()
  set(stubgen_working_dir ${CMAKE_INSTALL_PREFIX}/${NETGEN_INSTALL_DIR_PYTHON})
  set(ADDON_INSTALL_DIR_PYTHON ${NETGEN_INSTALL_DIR_PYTHON})
  set(ADDON_INSTALL_DIR_BIN ${NETGEN_INSTALL_DIR_BIN})
  set(ADDON_INSTALL_DIR_INCLUDE ${NETGEN_INSTALL_DIR_INCLUDE})
  set(ADDON_INSTALL_DIR_LIB ${NETGEN_INSTALL_DIR_LIB})
  set(ADDON_INSTALL_DIR_RES ${NETGEN_INSTALL_DIR_RES})
  set(ADDON_INSTALL_DIR_CMAKE ${NETGEN_INSTALL_DIR_CMAKE})
endif()

function(ngsolve_addon_set_relative_rpath target)
  if(APPLE)
    set(_origin "@loader_path")
  elseif(UNIX)
    set(_origin "\$ORIGIN")
  endif()
  if(_origin)
    foreach(_path ${ARGN})
      list(APPEND _rpaths "${_origin}/${_path}")
    endforeach()
    set_target_properties(${target} PROPERTIES INSTALL_RPATH "${_rpaths}" BUILD_RPATH_USE_ORIGIN TRUE)
  endif()
endfunction()

function(add_ngsolve_addon_library target)
  include(CMakePackageConfigHelpers)
  cmake_parse_arguments(ARG "" "PACKAGE;EXPORT_NAME"
    "SOURCES;PUBLIC_HEADERS" ${ARGN})
  if(NOT ARG_EXPORT_NAME)
    set(ARG_EXPORT_NAME "${target}")
  endif()
  if(SKBUILD)
    set(_package_destination "${ARG_PACKAGE}")
  else()
    set(_package_destination "${ADDON_INSTALL_DIR_PYTHON}/${ARG_PACKAGE}")
  endif()
  set(_cmake_destination "${_package_destination}/cmake")

  add_library(${target} SHARED ${ARG_SOURCES})
  add_library(${ARG_PACKAGE}::${ARG_EXPORT_NAME} ALIAS ${target})
  target_include_directories(${target} BEFORE PRIVATE $<TARGET_PROPERTY:ngsolve,INTERFACE_INCLUDE_DIRECTORIES>)
  target_include_directories(${target} PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}> $<INSTALL_INTERFACE:${_package_destination}/include>)
  target_link_libraries(${target} PUBLIC ngsolve Python3::${NGSOLVE_ADDON_PYTHON_COMPONENT})
  set_target_properties(${target} PROPERTIES CXX_STANDARD 20 EXPORT_NAME "${ARG_EXPORT_NAME}" MACOSX_RPATH TRUE)
  if(SKBUILD AND NOT WIN32)
    file(RELATIVE_PATH _ngsolve_lib "/${NGSOLVE_INSTALL_DIR_PYTHON}/${ARG_PACKAGE}" "/${NGSOLVE_INSTALL_DIR_LIB}")
    ngsolve_addon_set_relative_rpath(${target} "${_ngsolve_lib}")
  elseif(NOT WIN32)
    set_target_properties(${target} PROPERTIES INSTALL_RPATH "${NGSOLVE_LIBRARY_DIR}")
  endif()

  install(TARGETS ${target} EXPORT ${ARG_PACKAGE}-targets RUNTIME DESTINATION "${_package_destination}" LIBRARY DESTINATION "${_package_destination}" ARCHIVE DESTINATION "${_package_destination}")
  install(FILES ${ARG_PUBLIC_HEADERS} DESTINATION "${_package_destination}/include/${ARG_PACKAGE}")
  install(EXPORT ${ARG_PACKAGE}-targets FILE "${ARG_PACKAGE}Targets.cmake" NAMESPACE "${ARG_PACKAGE}::" DESTINATION "${_cmake_destination}")

  set(NGSOLVE_ADDON_PACKAGE "${ARG_PACKAGE}")
  configure_package_config_file( "${_NGSOLVE_ADDON_HELPER_DIR}/NGSolveAddonConfig.cmake.in" "${CMAKE_CURRENT_BINARY_DIR}/${ARG_PACKAGE}Config.cmake" INSTALL_DESTINATION "${_cmake_destination}")
  set(_version "${SKBUILD_PROJECT_VERSION_FULL}")
  if(NOT _version)
    set(_version "${PROJECT_VERSION}")
  endif()
  set(_config_files "${CMAKE_CURRENT_BINARY_DIR}/${ARG_PACKAGE}Config.cmake")
  if(_version)
    write_basic_package_version_file( "${CMAKE_CURRENT_BINARY_DIR}/${ARG_PACKAGE}ConfigVersion.cmake" VERSION "${_version}" COMPATIBILITY SameMajorVersion)
    list(APPEND _config_files "${CMAKE_CURRENT_BINARY_DIR}/${ARG_PACKAGE}ConfigVersion.cmake")
  endif()
  install(FILES ${_config_files} DESTINATION "${_cmake_destination}")
endfunction()

macro(ngsolve_generate_stub_files module_name)
  # Set PYTHONPATH so stubgen can import the addon module, and
  # propagate LD_LIBRARY_PATH so its native .so can load ngsolve shared libs.
  set(stubgen_path_sep ":")
  if(WIN32)
    set(stubgen_path_sep ";")
  endif()
  set(stubgen_directory "${CMAKE_CURRENT_BINARY_DIR}/stubs/${module_name}")
  install(CODE "
    set(ENV{PYTHONPATH} \"${stubgen_working_dir}${stubgen_path_sep}${NETGEN_PYTHON_DIR}\")
    set(ENV{LD_LIBRARY_PATH} \"${NETGEN_LIBRARY_DIR}:$ENV{LD_LIBRARY_PATH}\")
    file(MAKE_DIRECTORY \"${stubgen_directory}\")
    execute_process(
      WORKING_DIRECTORY \"${stubgen_working_dir}\"
      COMMAND \"${Python3_EXECUTABLE}\" -m pyngcore.stubgen -q -r -m ${module_name} -O \"${stubgen_directory}\"
    )")
  install(DIRECTORY ${stubgen_directory}/ DESTINATION ${ADDON_INSTALL_DIR_PYTHON}/${module_name})
endmacro()

message(STATUS "Install dir: ${CMAKE_INSTALL_PREFIX}")
