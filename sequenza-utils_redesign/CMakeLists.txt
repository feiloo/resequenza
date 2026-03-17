cmake_minimum_required(VERSION 3.20)

project(sequenza_core LANGUAGES CXX)

find_package(ZLIB REQUIRED)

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
        ZLIB::ZLIB
)
