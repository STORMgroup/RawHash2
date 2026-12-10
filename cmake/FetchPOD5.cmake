# FetchPOD5.cmake
# Download pre-built POD5 libraries for the current platform.
#
# Configurable:
#   POD5_VERSION     - version to download (default: 0.3.49)
#
# Sets:
#   POD5_INCLUDE_DIRS  - include path for POD5 headers
#   POD5_LIBRARIES     - list of static libraries to link
#   POD5_FOUND         - TRUE if POD5 is available

include(ExternalProject)

# POD5_VERSION is defined in the root CMakeLists.txt and can be overridden
# via cmake -DPOD5_VERSION=X.Y.Z
set(POD5_REPO "https://github.com/nanoporetech/pod5-file-format")
set(POD5_DOWNLOAD_DIR "${CMAKE_BINARY_DIR}/extern/pod5-${POD5_VERSION}")

# --- Determine platform-specific download URL and library paths ---

if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    if(CMAKE_SYSTEM_PROCESSOR MATCHES "aarch64|arm64|ARM64")
        set(POD5_URL "${POD5_REPO}/releases/download/${POD5_VERSION}/lib_pod5-${POD5_VERSION}-linux-arm64.tar.gz")
    else()
        set(POD5_URL "${POD5_REPO}/releases/download/${POD5_VERSION}/lib_pod5-${POD5_VERSION}-linux-x64.tar.gz")
    endif()

    # Linux uses lib for POD5 (0.3.49+ moved from lib64 to lib)
    set(POD5_LIB_SUBDIR "lib")

    # Linux includes jemalloc
    set(POD5_EXTRA_LIBS "${POD5_DOWNLOAD_DIR}/lib/libjemalloc_pic.a")

elseif(CMAKE_SYSTEM_NAME STREQUAL "Darwin")
    if(CMAKE_SYSTEM_PROCESSOR MATCHES "arm64|ARM64|aarch64")
        set(POD5_URL "${POD5_REPO}/releases/download/${POD5_VERSION}/lib_pod5-${POD5_VERSION}-osx-14.0-arm64.tar.gz")
    else()
        message(FATAL_ERROR "POD5 ${POD5_VERSION} does not provide pre-built binaries for macOS x86_64. "
                            "Use -DENABLE_POD5=OFF to build without POD5 support.")
    endif()

    # macOS uses lib
    set(POD5_LIB_SUBDIR "lib")
    set(POD5_EXTRA_LIBS "")

elseif(CMAKE_SYSTEM_NAME STREQUAL "Windows")
    set(POD5_URL "${POD5_REPO}/releases/download/${POD5_VERSION}/lib_pod5-${POD5_VERSION}-win-x64.tar.gz")
    set(POD5_LIB_SUBDIR "lib")
    set(POD5_EXTRA_LIBS "")
else()
    message(FATAL_ERROR "Unsupported platform for POD5: ${CMAKE_SYSTEM_NAME} ${CMAKE_SYSTEM_PROCESSOR}")
endif()

option(POD5_STATIC "Link POD5 statically on Linux (requires GCC 14+ for POD5 0.3.49)" OFF)

set(POD5_INCLUDE_DIRS "${POD5_DOWNLOAD_DIR}/include")
set(POD5_LIB_DIR "${POD5_DOWNLOAD_DIR}/${POD5_LIB_SUBDIR}")
if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND NOT POD5_STATIC)
    set(POD5_LIBRARIES "${POD5_LIB_DIR}/libpod5_format.so")
    set(POD5_RPATH "${POD5_LIB_DIR}")
else()
    set(POD5_LIBRARIES
        "${POD5_LIB_DIR}/libpod5_format.a"
        "${POD5_LIB_DIR}/libarrow.a"
        ${POD5_EXTRA_LIBS}
    )
    set(POD5_RPATH "")
endif()

message(STATUS "POD5 v${POD5_VERSION} will be downloaded from: ${POD5_URL}")

ExternalProject_Add(pod5_external
    URL             "${POD5_URL}"
    SOURCE_DIR      "${POD5_DOWNLOAD_DIR}"
    CONFIGURE_COMMAND ""
    BUILD_COMMAND     ""
    INSTALL_COMMAND   ""
    BUILD_BYPRODUCTS  ${POD5_LIBRARIES}
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
    LOG_DOWNLOAD      TRUE
)

set(POD5_FOUND TRUE)
