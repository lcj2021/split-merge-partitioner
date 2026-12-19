cmake_minimum_required(VERSION 3.12)
project(FSM_partitioner LANGUAGES CXX)

set(CMAKE_VERBOSE_MAKEFILE OFF)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

option(FSM_COMPACT_BID "Use uint8_t for partition IDs (max 254 partitions) to minimize memory on huge graphs" OFF)
if(FSM_COMPACT_BID)
    add_compile_definitions(FSM_USE_UINT8_BID)
    message(STATUS "Partition ID type (bid_t): uint8_t (FSM_COMPACT_BID=ON)")
else()
    message(STATUS "Partition ID type (bid_t): uint16_t (FSM_COMPACT_BID=OFF)")
endif()

if(DEFINED ENV{CONDA_PREFIX} AND NOT "$ENV{CONDA_PREFIX}" STREQUAL "")
    set(CONDA_PREFIX $ENV{CONDA_PREFIX})
    message(STATUS "Conda prefix: ${CONDA_PREFIX}")
    include_directories(${CONDA_PREFIX}/include)
    link_directories(${CONDA_PREFIX}/lib)
endif()

find_package(Threads REQUIRED)
find_package(glog REQUIRED)
find_package(gflags REQUIRED)
find_package(OpenMP REQUIRED)

if(TARGET glog::glog)
    set(GLOG_TARGET glog::glog)
else()
    set(GLOG_TARGET glog)
endif()

if(TARGET gflags::gflags)
    set(GFLAGS_TARGET gflags::gflags)
else()
    set(GFLAGS_TARGET gflags)
endif()

# Set a default build type if none was specified
if(NOT CMAKE_BUILD_TYPE)
    message(STATUS "Setting build type to 'Release' as none was specified.")
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Choose the type of build." FORCE)
endif()
set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Release" "Debug")

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall -g")
set(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE} -Ofast -DNDEBUG")

add_executable(
    main
    src/main.cpp
    src/conversions.cpp
    src/csr_graph.cpp
    src/ne_graph.cpp
    src/merger.cpp
    src/partitioner.cpp
    src/fsm_partitioner.cpp
    src/ne_partitioner.cpp
    src/hep_partitioner.cpp
    src/ebv_partitioner.cpp
    src/dbh_partitioner.cpp
    src/hdrf_partitioner.cpp
    src/rand_partitioner.cpp
    src/fennel_partitioner.cpp
    src/bpart_partitioner.cpp
    src/hybridbl_partitioner.cpp
    src/hybrid_partitioner.cpp
    src/vertex2edgepart.cpp
    src/edgelist2adjlist.cpp
)

target_link_libraries(
    main
    ${GFLAGS_TARGET}
    ${GLOG_TARGET}
    OpenMP::OpenMP_CXX
    Threads::Threads
)

add_executable(
    get_stat
    src/get_stat.cpp
)

target_link_libraries(
    get_stat
    ${GFLAGS_TARGET}
    ${GLOG_TARGET}
    Threads::Threads
)
