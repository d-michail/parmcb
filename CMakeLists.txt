cmake_minimum_required (VERSION 3.10 FATAL_ERROR)

project (parmcb VERSION 0.2.0 LANGUAGES CXX)

# the version is declared only in project(), the others follow it
set(VERSION "${PROJECT_VERSION_MAJOR}.${PROJECT_VERSION_MINOR}")
set(PACKAGE_VERSION "${PROJECT_VERSION}")
set(DESCRIPTION "Parallel Minimum Cycle Basis Library")

set(LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

message(STATUS "We are on a ${CMAKE_SYSTEM_NAME} system")
message(STATUS "The host processor is ${CMAKE_HOST_SYSTEM_PROCESSOR}")
message(STATUS "Building PARMCB library version: ${VERSION}")

## Add custom path with cmake modules
set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${CMAKE_SOURCE_DIR}/etc/cmake/")

## ensure out-of-source build
if(${CMAKE_SOURCE_DIR} STREQUAL ${CMAKE_BINARY_DIR})
    message(FATAL_ERROR "Requires an out-of-source build. Please create a separate build directory and run 'cmake path/to/parmcb [options]' there.")
endif(${CMAKE_SOURCE_DIR} STREQUAL ${CMAKE_BINARY_DIR})

## additional user-defined library directories
foreach(library ${CMAKE_EXTRA_LIBRARIES})
    link_directories(${library})
endforeach(library)

# Boost Libraries
set(Boost_DEBUG OFF)
set(Boost_USE_MULTITHREADED ON)
find_package (Boost REQUIRED COMPONENTS timer program_options thread mpi)
if(Boost_FOUND)
    message(STATUS "Will link against the following boost libraries: ${Boost_LIBRARIES}")
    message(STATUS "Boost includes: ${Boost_INCLUDE_DIRS}")
endif()

# Intel TBB
find_package(TBB)
if(TBB_FOUND)
    message(STATUS "Found TBB ${TBB_VERSION}")
endif()

# MPI
find_package(MPI COMPONENTS CXX)

# Use classic install dirs
include(GNUInstallDirs)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall")
set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} -g")
set(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE} -O3")

add_subdirectory(include/parmcb)
add_subdirectory(include/parmcb/detail)
add_subdirectory(include/parmcb/mpi)
set(GENERATED_INCLUDE_DIR ${PROJECT_BINARY_DIR}/include/parmcb)
include_directories(${PROJECT_SOURCE_DIR}/include ${PROJECT_BINARY_DIR}/include)

option(PARMCB_LOGGING "PARMCB_LOGGING" OFF)
option(PARMCB_INVARIANTS_CHECK "PARMCB_INVARIANTS_CHECK" ON)
# Measurements of the phases and the operations of the algorithms, for experiments (see include/parmcb/profile.hpp).
# Off by default: the library is then exactly the one without them.
option(PARMCB_PROFILING "PARMCB_PROFILING" OFF)
if(PARMCB_PROFILING)
    find_package(Git QUIET)
    set(PARMCB_GIT_COMMIT "unknown")
    set(PARMCB_GIT_DIRTY "unknown")
    if(GIT_FOUND AND EXISTS "${PROJECT_SOURCE_DIR}/.git")
        execute_process(COMMAND ${GIT_EXECUTABLE} rev-parse --short=12 HEAD
            WORKING_DIRECTORY ${PROJECT_SOURCE_DIR} OUTPUT_VARIABLE PARMCB_GIT_COMMIT OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
        execute_process(COMMAND ${GIT_EXECUTABLE} status --porcelain --untracked-files=no
            WORKING_DIRECTORY ${PROJECT_SOURCE_DIR} OUTPUT_VARIABLE PARMCB_GIT_STATUS OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
        if(PARMCB_GIT_STATUS STREQUAL "")
            set(PARMCB_GIT_DIRTY "false")
        else()
            set(PARMCB_GIT_DIRTY "true")
        endif()
    endif()
    string(TOUPPER "${CMAKE_BUILD_TYPE}" PARMCB_BUILD_TYPE_UPPER)
    set(PARMCB_BUILD_TYPE "${CMAKE_BUILD_TYPE}")
    string(STRIP "${CMAKE_CXX_FLAGS} ${CMAKE_CXX_FLAGS_${PARMCB_BUILD_TYPE_UPPER}}" PARMCB_BUILD_FLAGS)
endif()

set(PARMCB_HAVE_BOOST ${Boost_FOUND})
set(PARMCB_HAVE_TBB ${TBB_FOUND})
set(PARMCB_HAVE_MPI ${MPI_FOUND})

# If you have ABI problems, try this one
#add_definitions(-D_GLIBCXX_USE_CXX11_ABI=0)

add_library(parmcb INTERFACE)
target_include_directories(parmcb INTERFACE ${PROJECT_SOURCE_DIR}/include/)
configure_file(${PROJECT_SOURCE_DIR}/include/parmcb/config.hpp.in ${GENERATED_INCLUDE_DIR}/config.hpp)

install(FILES ${GENERATED_INCLUDE_DIR}/config.hpp DESTINATION include/parmcb)

set(
    DEMO_SOURCES
    "mcb-dimacs.cpp"
    "approx-mcb-dimacs.cpp"
    "collection-stats-dimacs.cpp"
    "mcb-directed-dimacs.cpp"
    "mcb-unweighted-dimacs.cpp"
)
foreach(demosourcefile ${DEMO_SOURCES})
    string(REPLACE ".cpp" "" demoname ${demosourcefile})
    add_executable(${demoname} ${PROJECT_SOURCE_DIR}/src/${demosourcefile})
    target_include_directories(${demoname} PUBLIC ${PROJECT_SOURCE_DIR}/include)
    target_include_directories(${demoname} PUBLIC ${Boost_INCLUDE_DIRS})
    target_link_libraries(${demoname} Boost::timer Boost::program_options Boost::thread)
    target_include_directories(${demoname} PUBLIC ${TBB_INCLUDE_DIRS})
    target_compile_definitions(${demoname} PUBLIC ${TBB_DEFINITIONS})
    target_link_libraries(${demoname} ${TBB_LIBRARIES})
endforeach(demosourcefile ${DEMO_SOURCES})

if (PARMCB_HAVE_TBB AND PARMCB_HAVE_MPI)
    set(
        DEMO_MPI_SOURCES
        "mcb-dimacs-mpi.cpp"
        "mcb-directed-dimacs-mpi.cpp"
    )
    foreach(demosourcefile ${DEMO_MPI_SOURCES})
        string(REPLACE ".cpp" "" demoname ${demosourcefile})
        add_executable(${demoname} ${PROJECT_SOURCE_DIR}/src/${demosourcefile})
        target_include_directories(${demoname} PUBLIC ${PROJECT_SOURCE_DIR}/include)
        target_include_directories(${demoname} PUBLIC ${Boost_INCLUDE_DIRS})
        target_link_libraries(${demoname} Boost::timer Boost::program_options Boost::thread Boost::mpi)
        target_include_directories(${demoname} PUBLIC ${TBB_INCLUDE_DIRS})
        target_compile_definitions(${demoname} PUBLIC ${TBB_DEFINITIONS})
        target_link_libraries(${demoname} ${TBB_LIBRARIES})
        target_include_directories(${demoname} PUBLIC ${MPI_C_INCLUDE_PATH})
        target_link_libraries(${demoname} MPI::MPI_CXX)
    endforeach(demosourcefile ${DEMO_MPI_SOURCES})
endif()


enable_testing()
include(CTest)
set(
    TEST_SOURCES
    "test_fp.cpp"
    "test_forest_index.cpp"
    "test_as_undirected_dijkstra.cpp"
    "test_spvecfp.cpp"
    "test_fvs.cpp"
    "test_mcb.cpp"
    "test_mcb1.cpp"
    "test_mcb2.cpp"
    "test_mcb_multiple_edges.cpp"
    "test_mcb_self_loops.cpp"
    "test_approx_mcb.cpp"
    "test_approx_mcb1.cpp"
    "test_dir_mcb.cpp"
    "test_mcb_directed.cpp"
    "test_tbb_concurrency.cpp"
    "test_directed_primes.cpp"
    "test_approx_mcb_directed.cpp"
    "test_mcb_unweighted.cpp"
    "test_mcb_horton.cpp"
    "test_mcb_iso_bs.cpp"
    "test_mcb_directed_iso_bs.cpp"
    "test_iso_detection.cpp"
    "test_certificate.cpp"
    "test_approx_weighted.cpp"
    "test_approx_iso_bs.cpp"
    "test_approx2_landmark.cpp"
    "test_weighted_signed_search.cpp"
    "test_sptrees_lookup.cpp"
    "test_lex_dijkstra.cpp"
    "test_profile.cpp"
    "test_zero_weights.cpp"
)
foreach(testsourcefile ${TEST_SOURCES})
    string(REPLACE ".cpp" "" testname ${testsourcefile})
    add_executable(${testname} ${PROJECT_SOURCE_DIR}/test/${testsourcefile})
    target_include_directories(${testname} PUBLIC ${PROJECT_SOURCE_DIR}/include)
    target_include_directories(${testname} PUBLIC ${Boost_INCLUDE_DIRS})
    target_link_libraries(${testname} Boost::timer)
    target_include_directories(${testname} PUBLIC ${TBB_INCLUDE_DIRS})
    target_compile_definitions(${testname} PUBLIC ${TBB_DEFINITIONS})
    target_link_libraries(${testname} ${TBB_LIBRARIES})
    add_test(NAME ${testname} COMMAND ${testname})
endforeach(testsourcefile ${TEST_SOURCES})

# Tests of the MPI algorithms, which are programs for mpirun. They run with several numbers of processes, more than the
# cores are not a problem.
if(PARMCB_HAVE_TBB AND PARMCB_HAVE_MPI)
    add_executable(test_mcb_mpi ${PROJECT_SOURCE_DIR}/test/test_mcb_mpi.cpp)
    target_include_directories(test_mcb_mpi PUBLIC ${PROJECT_SOURCE_DIR}/include)
    target_include_directories(test_mcb_mpi PUBLIC ${Boost_INCLUDE_DIRS})
    target_link_libraries(test_mcb_mpi Boost::timer Boost::thread Boost::mpi)
    target_include_directories(test_mcb_mpi PUBLIC ${TBB_INCLUDE_DIRS})
    target_compile_definitions(test_mcb_mpi PUBLIC ${TBB_DEFINITIONS})
    target_link_libraries(test_mcb_mpi ${TBB_LIBRARIES})
    target_include_directories(test_mcb_mpi PUBLIC ${MPI_C_INCLUDE_PATH})
    target_link_libraries(test_mcb_mpi MPI::MPI_CXX)
    foreach(nprocs 1 2 3 4 7)
        add_test(NAME test_mcb_mpi_${nprocs}
                COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${nprocs} ${MPIEXEC_PREFLAGS}
                        $<TARGET_FILE:test_mcb_mpi> ${MPIEXEC_POSTFLAGS})
        # Open MPI refuses to start more processes than cores, unless it is told to. Other implementations ignore this.
        set_tests_properties(test_mcb_mpi_${nprocs} PROPERTIES
                ENVIRONMENT "OMPI_MCA_rmaps_base_oversubscribe=1;OMPI_ALLOW_RUN_AS_ROOT=1;OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1"
                TIMEOUT 600)
    endforeach(nprocs)
endif()

# Examples, small programs which show how to use the library. They run as tests, so that they are always correct.
option(PARMCB_BUILD_EXAMPLES "Build and test the examples" ON)
if(PARMCB_BUILD_EXAMPLES)
    set(EXAMPLES sequential parallel_tbb unweighted directed approximation binary_search certificate read_dimacs)
    foreach(example ${EXAMPLES})
        add_executable(example_${example} ${PROJECT_SOURCE_DIR}/examples/${example}.cpp)
        target_include_directories(example_${example} PUBLIC ${PROJECT_SOURCE_DIR}/include)
        target_include_directories(example_${example} PUBLIC ${Boost_INCLUDE_DIRS})
        target_link_libraries(example_${example} Boost::timer)
        target_include_directories(example_${example} PUBLIC ${TBB_INCLUDE_DIRS})
        target_compile_definitions(example_${example} PUBLIC ${TBB_DEFINITIONS})
        target_link_libraries(example_${example} ${TBB_LIBRARIES})
        add_test(NAME example_${example} COMMAND example_${example})
    endforeach(example)
    # the example which reads a file runs from the folder of the examples, where the file is
    set_tests_properties(example_read_dimacs PROPERTIES WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/examples)

    if(PARMCB_PROFILING)
        add_executable(example_profiling ${PROJECT_SOURCE_DIR}/examples/profiling.cpp)
        target_include_directories(example_profiling PUBLIC ${PROJECT_SOURCE_DIR}/include)
        target_include_directories(example_profiling PUBLIC ${Boost_INCLUDE_DIRS})
        target_link_libraries(example_profiling Boost::timer)
        target_include_directories(example_profiling PUBLIC ${TBB_INCLUDE_DIRS})
        target_compile_definitions(example_profiling PUBLIC ${TBB_DEFINITIONS})
        target_link_libraries(example_profiling ${TBB_LIBRARIES})
        add_test(NAME example_profiling COMMAND example_profiling ${PROJECT_BINARY_DIR}/example_profile.json)
    endif()

    if(PARMCB_HAVE_TBB AND PARMCB_HAVE_MPI)
        add_executable(example_mpi ${PROJECT_SOURCE_DIR}/examples/mpi.cpp)
        target_include_directories(example_mpi PUBLIC ${PROJECT_SOURCE_DIR}/include)
        target_include_directories(example_mpi PUBLIC ${Boost_INCLUDE_DIRS})
        target_link_libraries(example_mpi Boost::timer Boost::thread Boost::mpi)
        target_include_directories(example_mpi PUBLIC ${TBB_INCLUDE_DIRS})
        target_compile_definitions(example_mpi PUBLIC ${TBB_DEFINITIONS})
        target_link_libraries(example_mpi ${TBB_LIBRARIES})
        target_include_directories(example_mpi PUBLIC ${MPI_C_INCLUDE_PATH})
        target_link_libraries(example_mpi MPI::MPI_CXX)
        add_test(NAME example_mpi
                COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
                        $<TARGET_FILE:example_mpi> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(example_mpi PROPERTIES
                ENVIRONMENT "OMPI_MCA_rmaps_base_oversubscribe=1;OMPI_ALLOW_RUN_AS_ROOT=1;OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1"
                TIMEOUT 300)
    endif()
endif()

if(PARMCB_HAVE_TBB AND PARMCB_HAVE_MPI)
   set(INSTALL_TARGETS "parmcb" "mcb-dimacs" "mcb-directed-dimacs" "mcb-unweighted-dimacs" "mcb-dimacs-mpi" "mcb-directed-dimacs-mpi")
else()
   set(INSTALL_TARGETS "parmcb" "mcb-dimacs" "mcb-directed-dimacs" "mcb-unweighted-dimacs")
endif()

install(TARGETS ${INSTALL_TARGETS}
        RUNTIME DESTINATION bin
        INCLUDES DESTINATION include
        )

# Packaging support
set(CPACK_PACKAGE_VENDOR "Dimitrios Michail")
set(CPACK_PACKAGE_DESCRIPTION_SUMMARY "Minimum Cycle Basis Library")
set(CPACK_PACKAGE_VERSION_MAJOR ${PROJECT_VERSION_MAJOR})
set(CPACK_PACKAGE_VERSION_MINOR ${PROJECT_VERSION_MINOR})
set(CPACK_PACKAGE_VERSION_PATCH ${PROJECT_VERSION_PATCH})
set(CPACK_RESOURCE_FILE_LICENSE ${PROJECT_SOURCE_DIR}/LICENSE)
set(CPACK_RESOURCE_FILE_README ${PROJECT_SOURCE_DIR}/README.md)
set(CPACK_GENERATOR "DEB;TGZ")
set(CPACK_DEBIAN_PACKAGE_MAINTAINER "DM")
include(CPack)


