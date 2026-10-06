cmake_minimum_required(VERSION 3.20)

project(sequenza_core LANGUAGES CXX)

include(CTest)
find_package(PkgConfig REQUIRED)
find_package(ZLIB REQUIRED)
pkg_check_modules(HTSLIB REQUIRED IMPORTED_TARGET htslib)

add_library(sequenza_core STATIC
    sequenza_core/src/core.cpp
    sequenza_core/src/parsers.cpp
)
add_library(sequenza::core ALIAS sequenza_core)

target_compile_features(sequenza_core PUBLIC cxx_std_17)
set_target_properties(sequenza_core PROPERTIES
    POSITION_INDEPENDENT_CODE ON
)

target_include_directories(sequenza_core
    PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/sequenza_core/include
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/sequenza_core/src
)

target_link_libraries(sequenza_core
    PUBLIC
        PkgConfig::HTSLIB
        ZLIB::ZLIB
)

if(BUILD_TESTING)
    add_executable(sequenza_core_region_selection_test
        tests/region_selection_test.cpp
    )
    target_link_libraries(sequenza_core_region_selection_test
        PRIVATE
            sequenza::core
    )
    add_test(
        NAME sequenza_core_region_selection
        COMMAND sequenza_core_region_selection_test
    )
    add_executable(sequenza_core_pileup_validation_test
        tests/pileup_validation_test.cpp
    )
    target_include_directories(sequenza_core_pileup_validation_test PRIVATE
        sequenza_core/src
    )
    target_link_libraries(sequenza_core_pileup_validation_test PRIVATE
        sequenza::core
    )
    add_test(
        NAME sequenza_core_pileup_validation
        COMMAND sequenza_core_pileup_validation_test
    )
endif()
