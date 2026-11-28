cmake_minimum_required(VERSION 3.16)
project(JParallaxCorrect LANGUAGES Fortran)

# BinaryBuilder (クロスコンパイル) で標準の配置先 (bin / lib) を使うために必須
include(GNUInstallDirs)

# 以下 2 行は .mod ファイルのインストールであるが, BinaryBuild.jl では .so のみあればよいのなくてもよい.
# 必ず add_library より前に記述
# Fortranモジュールファイル (.mod) の出力先を整理
set(CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/mod)
file(MAKE_DIRECTORY ${CMAKE_Fortran_MODULE_DIRECTORY})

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

# 以下 1 行も .mod ファイルのインストールであるが, BinaryBuild.jl では .so のみあればよいのなくてもよい.
# 2. インストール時にディレクトリごと include/ へコピー)
install(DIRECTORY ${CMAKE_Fortran_MODULE_DIRECTORY}/
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
)
#target_include_directories(JParallaxCorrect PUBLIC
#    $<BUILD_INTERFACE:${CMAKE_Fortran_MODULE_DIRECTORY}>
#    $<INSTALL_INTERFACE:include>
#)

# 注意: BinaryBuilder環境では CompilerSupportLibraries_jll が
# libgfortran を自動提供するため、-static-libgfortran は付けないのが推奨です。

# BinaryBuilderが成果物を収集できるよう install ルールを定義
install(TARGETS JParallaxCorrect
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}  # Windows の .dll はここ (bin/) に配置される
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}  # Linux(.so) / macOS(.dylib) はここ (lib/) に配置される
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}  # インポートライブラリ (.dll.a)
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

