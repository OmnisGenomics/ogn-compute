# Resolve the external 32-bit dependency on the consuming host. Never embed
# the build machine's library or include path in the installed package.
if(NOT TARGET OGNCompute::divsufsort)
  find_path(OGNCompute_DIVSUFSORT_INCLUDE_DIR NAMES divsufsort.h)
  find_library(OGNCompute_DIVSUFSORT_LIBRARY NAMES divsufsort)
  mark_as_advanced(OGNCompute_DIVSUFSORT_INCLUDE_DIR OGNCompute_DIVSUFSORT_LIBRARY)
  if(OGNCompute_DIVSUFSORT_INCLUDE_DIR AND OGNCompute_DIVSUFSORT_LIBRARY)
    add_library(OGNCompute::divsufsort UNKNOWN IMPORTED)
    set_target_properties(OGNCompute::divsufsort PROPERTIES
      IMPORTED_LOCATION "${OGNCompute_DIVSUFSORT_LIBRARY}"
      INTERFACE_INCLUDE_DIRECTORIES "${OGNCompute_DIVSUFSORT_INCLUDE_DIR}")
  else()
    set(OGNCompute_NOT_FOUND_MESSAGE
        "OGN Compute requires divsufsort.h and libdivsufsort. Install libdivsufsort-dev or set CMAKE_PREFIX_PATH to its prefix.")
  endif()
endif()
