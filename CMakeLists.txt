cmake_minimum_required(VERSION 3.20)
project(OGNCompute VERSION 0.1.0 LANGUAGES CXX)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
include(CTest)
option(OGN_COMPUTE_BUILD_EXAMPLES "Build the four CPU examples" OFF)
set(CMAKE_CXX_EXTENSIONS OFF)

set(ogn_root "${CMAKE_CURRENT_SOURCE_DIR}")

include(cmake/OGNComputeDivsufsort.cmake)
if(NOT TARGET OGNCompute::divsufsort)
  message(FATAL_ERROR "${OGNCompute_NOT_FOUND_MESSAGE}")
endif()

add_library(ogn_compute STATIC
  "${ogn_root}/src/cpu/sw_affine_cpu.cpp"
  "${ogn_root}/src/cpu/wfa_affine_cpu.cpp"
  "${ogn_root}/src/cpu/pairhmm_cpu.cpp"
  "${ogn_root}/src/fm/fm_index.cpp")
set_target_properties(ogn_compute PROPERTIES EXPORT_NAME Compute)
add_library(OGN::Compute ALIAS ogn_compute)
target_compile_features(ogn_compute PUBLIC cxx_std_20)
target_link_libraries(ogn_compute PRIVATE OGNCompute::divsufsort)

# Use only the six public headers for both build and install interfaces.
# No other include directory from the engine can satisfy a missing dependency.
function(ogn_compute_header source name)
  configure_file("${ogn_root}/${source}" "${CMAKE_CURRENT_BINARY_DIR}/headers/${name}" COPYONLY)
  get_filename_component(folder "${name}" DIRECTORY)
  install(FILES "${CMAKE_CURRENT_BINARY_DIR}/headers/${name}"
          DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/${folder}")
endfunction()
foreach(header IN ITEMS cpu/sw_affine_cpu.hpp cpu/wfa_affine_cpu.hpp
                        cpu/pairhmm_cpu.hpp fm/fm_index.hpp)
  ogn_compute_header("include/ogn/${header}" "ogn/${header}")
endforeach()
ogn_compute_header(OGN/sw/include/OGN/sw/sw_types.hpp OGN/sw/sw_types.hpp)
ogn_compute_header(OGN/pairhmm/pairhmm_types.hpp pairhmm/pairhmm_types.hpp)
target_include_directories(ogn_compute PUBLIC
  "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/headers>"
  "$<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>")

if(BUILD_TESTING)
  function(ogn_compute_test primitive file)
    set(name "ogn_${primitive}_test")
    add_executable(${name} "${ogn_root}/tests/${file}")
    target_link_libraries(${name} PRIVATE OGN::Compute)
    if(MSVC)
      target_compile_options(${name} PRIVATE /UNDEBUG)
    else()
      target_compile_options(${name} PRIVATE -UNDEBUG)
    endif()
    add_test(NAME ${name} COMMAND ${name})
  endfunction()
  ogn_compute_test(sw sw/test_sw_cpu.cpp)
  ogn_compute_test(wfa wfa/test_wfa_cpu.cpp)
  ogn_compute_test(pairhmm test_pairhmm_cpu.cpp)
  ogn_compute_test(fm fm/test_fm_index.cpp)
endif()
if(OGN_COMPUTE_BUILD_EXAMPLES)
  add_subdirectory(examples)
endif()

set(ogn_cmake_dir "${CMAKE_INSTALL_LIBDIR}/cmake/OGNCompute")
write_basic_package_version_file(
  "${CMAKE_CURRENT_BINARY_DIR}/OGNComputeConfigVersion.cmake"
  VERSION "${PROJECT_VERSION}" COMPATIBILITY ExactVersion)
configure_package_config_file(
  cmake/OGNComputeConfig.cmake.in
  "${CMAKE_CURRENT_BINARY_DIR}/OGNComputeConfig.cmake"
  INSTALL_DESTINATION "${ogn_cmake_dir}")
install(TARGETS ogn_compute EXPORT OGNComputeTargets
        ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}")
install(EXPORT OGNComputeTargets NAMESPACE OGN:: DESTINATION "${ogn_cmake_dir}")
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/OGNComputeConfig.cmake"
              "${CMAKE_CURRENT_BINARY_DIR}/OGNComputeConfigVersion.cmake"
              cmake/OGNComputeDivsufsort.cmake DESTINATION "${ogn_cmake_dir}")
install(FILES "${ogn_root}/LICENSE" "${ogn_root}/NOTICE" "${ogn_root}/THIRD_PARTY_NOTICES.md"
        DESTINATION "${CMAKE_INSTALL_DATADIR}/OGNCompute")
