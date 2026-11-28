cmake_minimum_required(VERSION 3.16)
project(JParallaxCorrect LANGUAGES Fortran)

# 共有ライブラリとしてビルドすることを明示
add_library(JParallaxCorrect SHARED
	src/parallax_core.f90
	src/c_interface.f90
)

# 位置独立コード (-fPIC) を有効化（Linux/macOSでの共有ライブラリ作成に必須）
set_target_properties(JParallaxCorrect PROPERTIES
	POSITION_INDEPENDENT_CODE ON
)

# Windows (MinGW等) で .dll に加えてインポートライブラリ (.dll.a / .lib) を出力させる設定
# （C/C++等からリンクする際や、シンボル公開の手間を省くために推奨）
if(WIN32)
set_target_properties(JParallaxCorrect PROPERTIES
        WINDOWS_EXPORT_ALL_SYMBOLS ON
    )
endif()

# Fortranモジュールファイル (.mod) の出力先を整理
set(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod)
target_include_directories(JParallaxCorrect PUBLIC
    $<BUILD_INTERFACE:${CMAKE_Fortran_MODULE_DIRECTORY}>
    $<INSTALL_INTERFACE:include>
)

# コンパイラオプションの設定（gfortran向け）
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
target_compile_options(JParallaxCorrect PRIVATE
        -Wall
        -Wextra
        $<$<CONFIG:Release>:-O2>
        $<$<CONFIG:Debug>:-g -fcheck=all>
    )
endif()

