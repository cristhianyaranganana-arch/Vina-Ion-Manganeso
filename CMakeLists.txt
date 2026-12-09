cmake_minimum_required(VERSION 3.12)

# ---------------------------------------------------------------------------
# Vina-Ion-Manganeso (plan maestro V2, §5.1): single version source of truth.
# The VERSION file holds the full identifier ("1.1.7-dev"); CMake reads it,
# passes the numeric core to project(VERSION ...) and the full string to the
# generated src/lib/version.h (from version.h.in) consumed by main.cpp and
# split.cpp. Until 1.1.7-i the tree carried three contradictory identifiers
# (banner v1.1.6, docs 1.1.7-dev, citation v1.0.0).
file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/VERSION" VIM_VERSION_FULL LIMIT_COUNT 1)
string(STRIP "${VIM_VERSION_FULL}" VIM_VERSION_FULL)
string(REGEX MATCH "^[0-9]+\\.[0-9]+\\.[0-9]+" VIM_VERSION_NUMERIC "${VIM_VERSION_FULL}")
if(NOT VIM_VERSION_NUMERIC)
    message(FATAL_ERROR "VERSION file does not start with a numeric x.y.z: '${VIM_VERSION_FULL}'")
endif()

project(Vina-Ion-Metal VERSION ${VIM_VERSION_NUMERIC} LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# Vina-Ion-Manganeso (§5.1): generate the single version header.
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lib/version.h.in
    ${CMAKE_CURRENT_SOURCE_DIR}/src/lib/version.h
    @ONLY
)

# Vina-Ion-Metal (audit #12): prefer STATIC Boost linking by default so that
# source builds produce portable binaries (the previous behavior linked Boost
# dynamically unless the CI passed an explicit flag). Set
# -DBoost_USE_STATIC_LIBS=OFF (or -DBOOST_STATIC=OFF below) to fall back.
option(BOOST_STATIC "Prefer static Boost libraries for portable binaries" ON)
if(BOOST_STATIC AND NOT DEFINED Boost_USE_STATIC_LIBS)
    set(Boost_USE_STATIC_LIBS ON)
endif()

# Vina-Ion-Manganeso (CI fix): "system" removed from Boost COMPONENTS —
# boost_system is header-only since Boost 1.69 and is no longer shipped as a
# separate library by Boost >= 1.90 / recent libboost-all-dev packages.
find_package(Boost 1.65 QUIET COMPONENTS
    thread
    serialization
    filesystem
    program_options
)
if(NOT Boost_FOUND AND BOOST_STATIC)
    # Static Boost not available on this system: retry with dynamic linking
    # (matches upstream Vina behavior) and warn about portability.
    message(WARNING "Static Boost libraries not found; falling back to dynamic linking. The resulting binary will depend on the system Boost runtime.")
    set(Boost_USE_STATIC_LIBS OFF)
    set(Boost_DIR "" CACHE STRING "" FORCE)
    unset(Boost_LIBRARIES CACHE)
    unset(Boost_INCLUDE_DIRS CACHE)
    find_package(Boost 1.65 REQUIRED COMPONENTS
        thread
        serialization
        filesystem
        program_options
    )
elseif(NOT Boost_FOUND)
    find_package(Boost 1.65 REQUIRED COMPONENTS
        thread
        serialization
        filesystem
        program_options
    )
endif()
find_package(Threads REQUIRED)

set(VINA_ION_METAL_LIB_SOURCES
    src/lib/ad4cache.cpp
    src/lib/cache.cpp
    src/lib/conf_independent.cpp
    src/lib/coords.cpp
    src/lib/grid.cpp
    src/lib/interaction_profile.cpp
    src/lib/ligand_smiles.cpp
    src/lib/metal_parameters.cpp
    src/lib/metal_scoring.cpp
    src/lib/model.cpp
    src/lib/monte_carlo.cpp
    src/lib/mutate.cpp
    src/lib/non_cache.cpp
    src/lib/parallel_mc.cpp
    src/lib/parse_pdbqt.cpp
    src/lib/quasi_newton.cpp
    src/lib/quaternion.cpp
    src/lib/random.cpp
    src/lib/szv_grid.cpp
    src/lib/utils.cpp
    src/lib/vina.cpp
)

add_library(vina_ion_metal_core STATIC ${VINA_ION_METAL_LIB_SOURCES})
target_include_directories(vina_ion_metal_core PUBLIC src/lib ${Boost_INCLUDE_DIRS})
target_link_libraries(vina_ion_metal_core PUBLIC ${Boost_LIBRARIES} Threads::Threads)

add_executable(vina src/main/main.cpp)
target_link_libraries(vina PRIVATE vina_ion_metal_core)

add_executable(vina_split src/split/split.cpp)
target_link_libraries(vina_split PRIVATE vina_ion_metal_core)

install(TARGETS vina vina_split RUNTIME DESTINATION bin)

include(CTest)
if(BUILD_TESTING)
    add_executable(metal_gradient_test tests/metal_gradient_test.cpp)
    target_link_libraries(metal_gradient_test PRIVATE vina_ion_metal_core)
    add_test(NAME metal_gradient COMMAND metal_gradient_test)

    # Vina-Ion-Metal 1.1: energy-accounting regression guard (the final-score
    # metal cancellation fix; see docs/ENERGY_ACCOUNTING.md)
    add_executable(energy_accounting_test tests/energy_accounting_test.cpp)
    target_link_libraries(energy_accounting_test PRIVATE vina_ion_metal_core)
    add_test(NAME energy_accounting COMMAND energy_accounting_test)

    find_package(Python3 COMPONENTS Interpreter)
    if(Python3_FOUND)
        add_test(NAME cn_detection
            COMMAND Python3::Interpreter
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_cn_detection.py
                $<TARGET_FILE:vina>
                ${CMAKE_CURRENT_SOURCE_DIR}
        )
        # Vina-Ion-Metal 1.1: the metal coordination energy must enter the
        # FINAL reported affinity (regression for the cancellation bug)
        add_test(NAME final_score_metal
            COMMAND Python3::Interpreter
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_final_score_metal.py
                $<TARGET_FILE:vina>
        )
        # Vina-Ion-Metal 1.1: per-site metal profiles + interaction profile export
        add_test(NAME metal_profile
            COMMAND Python3::Interpreter
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_metal_profile.py
                $<TARGET_FILE:vina>
                ${CMAKE_CURRENT_SOURCE_DIR}
        )
        # Vina-Ion-Metal (audit #1): protect the byte-identical promise for
        # receptors containing UNPARAMETRIZED metals (Na, K, Co, ...).
        add_test(NAME unparametrized_metal
            COMMAND Python3::Interpreter
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_unparametrized_metal.py
                $<TARGET_FILE:vina>
                ${CMAKE_CURRENT_SOURCE_DIR}
        )
        # ---- Vina-Ion-Manganeso (P1.2): the complete test inventory in
        # CTest. Until 1.1.7-i only 7 of the suite categories were
        # registered; multi_site, donor_chemistry, taxonomy_geometry,
        # f6_class_targets, chain_filter and chemistry_first ran ONLY through
        # scripts/run_all_tests.sh, so a CTest-only consumer believed they
        # did not exist.
        add_test(NAME multi_site_profile
            COMMAND Python3::Interpreter
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_multi_site_profile.py
                $<TARGET_FILE:vina>
                ${CMAKE_CURRENT_SOURCE_DIR}
        )
        add_test(NAME donor_chemistry
            COMMAND Python3::Interpreter
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_donor_chemistry.py
                $<TARGET_FILE:vina>
                ${CMAKE_CURRENT_SOURCE_DIR}
        )
        add_test(NAME taxonomy_geometry
            COMMAND Python3::Interpreter
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_taxonomy_geometry.py
                $<TARGET_FILE:vina>
                ${CMAKE_CURRENT_SOURCE_DIR}
        )
        add_test(NAME f6_class_targets
            COMMAND Python3::Interpreter
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_f6_class_targets.py
                $<TARGET_FILE:vina>
                ${CMAKE_CURRENT_SOURCE_DIR}
        )
        add_test(NAME chain_filter
            COMMAND Python3::Interpreter
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_chain_filter.py
                $<TARGET_FILE:vina>
                ${CMAKE_CURRENT_SOURCE_DIR}
        )
        add_test(NAME chemistry_first
            COMMAND Python3::Interpreter
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_chemistry_first.py
                $<TARGET_FILE:vina>
                ${CMAKE_CURRENT_SOURCE_DIR}
        )
        # 1.1.7-i (P0): the new chemical-identity and profile-consistency
        # regressions of plan maestro V2 §3/§4.
        add_test(NAME imidazole_ab
            COMMAND Python3::Interpreter
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_imidazole_ab.py
                $<TARGET_FILE:vina>
        )
        add_test(NAME so_chemistry
            COMMAND Python3::Interpreter
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_so_chemistry.py
                $<TARGET_FILE:vina>
        )
        add_test(NAME profile_cn_consistency
            COMMAND Python3::Interpreter
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_profile_cn_consistency.py
                $<TARGET_FILE:vina>
        )
        add_test(NAME donor_element_matrix
            COMMAND Python3::Interpreter
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_donor_element_matrix.py
                $<TARGET_FILE:vina>
        )
    endif()

    # Vina-Ion-Metal (audit #13): the regression test is now registered in CTest.
    # It requires a reference AutoDock Vina 1.2.7 binary; provide it through the
    # VINA_REFERENCE_BIN environment variable (the CI downloads it explicitly).
    # Without a reference the test SKIPS (exit 77, the CTest SKIP_RETURN_CODE)
    # instead of failing - a SKIP is never counted as PASS.
    find_program(BASH_EXECUTABLE bash)
    if(BASH_EXECUTABLE)
        add_test(NAME regression_no_metal
            COMMAND ${BASH_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_regression_no_metal.sh
                $<TARGET_FILE:vina>
        )
        set_tests_properties(regression_no_metal PROPERTIES SKIP_RETURN_CODE 77)
    endif()
endif()
