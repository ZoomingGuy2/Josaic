# Immutable source archives shared by CMake and offline platform builds.
set(JOSAIC_DEPENDENCIES CMakeSuiteSparse)
set(JOSAIC_SOURCE_DEPENDENCIES JEMALLOC)

set(JOSAIC_CMakeSuiteSparse_URL "https://codeload.github.com/JoeyDelp/CMakeSuiteSparse/tar.gz/f4bc35614c99dd1853a807108d18bb56ea6d9348")
set(JOSAIC_CMakeSuiteSparse_SHA256 "fbb4132ac9dc176845d6c36c160d9a13c7af4fb77b5b69c3fdd1086ea9d87c98")
set(JOSAIC_CMakeSuiteSparse_ROOT "CMakeSuiteSparse-f4bc35614c99dd1853a807108d18bb56ea6d9348")

# Bundled allocator for release builds. Kept out of JOSAIC_DEPENDENCIES because
# it is built by the release driver rather than added as a CMake package.
set(JOSAIC_JEMALLOC_URL "https://github.com/jemalloc/jemalloc/releases/download/5.4.0/jemalloc-5.4.0.tar.bz2")
set(JOSAIC_JEMALLOC_SHA256 "200776fac271093e7c2f21edd6d62657ecd2be578d9328633f2a86bfa6ef4f1d")
set(JOSAIC_JEMALLOC_ROOT "jemalloc-5.4.0")
set(JOSAIC_JEMALLOC_ARCHIVE_SUFFIX ".tar.bz2")
