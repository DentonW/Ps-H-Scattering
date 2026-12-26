cmake_minimum_required(VERSION 3.29)
project(PsHScattering LANGUAGES C CXX Fortran)

# Written for Intel oneAPI on Windows (icx + ifx + oneMKL), x64.
if(NOT CMAKE_Fortran_COMPILER_ID STREQUAL "IntelLLVM" OR NOT CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")
    message(FATAL_ERROR "Configure from a oneAPI prompt with icx and ifx (see build.cmd).")
endif()

option(PSH_USE_MPI "Build the long-range and Todd method codes with MPI" OFF)

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")

set(MKL_ARCH intel64)
set(MKL_INTERFACE lp64)
set(MKL_THREADING intel_thread)
find_package(MKL CONFIG REQUIRED)
find_package(OpenMP REQUIRED)
find_package(GSL REQUIRED)
if(PSH_USE_MPI)
    find_package(MPI REQUIRED)
endif()

# 80-bit long double and x87 extended precision, as in the original projects.
set(PSH_CXX_FLAGS /Qlong-double /Qpc80)
set(PSH_Fortran_FLAGS /extend-source:132 /heap-arrays)

# Settings shared by every program.
function(psh_common target)
    set_target_properties(${target} PROPERTIES
        Fortran_MODULE_DIRECTORY "${CMAKE_BINARY_DIR}/mod/${target}")
    target_compile_options(${target} PRIVATE
        "$<$<COMPILE_LANGUAGE:CXX>:${PSH_CXX_FLAGS}>"
        "$<$<COMPILE_LANGUAGE:Fortran>:${PSH_Fortran_FLAGS}>")
    # The quad-precision arrays overflow the original 10 MB reserve.
    target_link_options(${target} PRIVATE "LINKER:/STACK:200000000")
    target_link_libraries(${target} PRIVATE
        MKL::MKL
        OpenMP::OpenMP_C OpenMP::OpenMP_CXX OpenMP::OpenMP_Fortran)
endfunction()

# Short-range (Fortran). PACHUCKI lists the files used from dir/Pachucki.
function(psh_short target dir)
    cmake_parse_arguments(ARG "MINIMIZE" "" "SOURCES;PACHUCKI" ${ARGN})
    list(TRANSFORM ARG_SOURCES PREPEND "${dir}/")
    list(TRANSFORM ARG_PACHUCKI PREPEND "${dir}/Pachucki/")
    add_executable(${target} ${ARG_SOURCES} ${ARG_PACHUCKI})
    psh_common(${target})
    if(ARG_MINIMIZE)
        target_sources(${target} PRIVATE "${dir}/Minimize.c")
        target_link_libraries(${target} PRIVATE GSL::gsl GSL::gslcblas)
    endif()
endfunction()

# Long-range (C++).
function(psh_long target dir)
    cmake_parse_arguments(ARG "TINYXML;RADIAL" "" "" ${ARGN})
    set(sources "Gaussian Integration.cpp" "Long-Range.cpp" "Phase Shift.cpp"
                "Ps-H Scattering.cpp" "Short-Range.cpp" "Vector Gaussian Integration.cpp")
    if(ARG_TINYXML)
        list(APPEND sources tinyxml2.cpp)
    endif()
    if(ARG_RADIAL)
        list(APPEND sources "Radial Integration.cpp")
    endif()
    list(TRANSFORM sources PREPEND "${dir}/")
    add_executable(${target} ${sources})
    psh_common(${target})
    target_compile_definitions(${target} PRIVATE _CRT_SECURE_NO_WARNINGS)
    target_link_libraries(${target} PRIVATE GSL::gsl GSL::gslcblas)
    if(PSH_USE_MPI)
        target_link_libraries(${target} PRIVATE MPI::MPI_CXX)
    else()
        target_compile_definitions(${target} PRIVATE NO_MPI)
    endif()
endfunction()

set(pachucki_all gamma.f idx.f dilog.f90 ydplog.f90 ygam.f90 ygam1s.f90 invsg.f90 leq1s.f90)
set(pachucki_p gamma.f idx.f dilog.f90 ydplog.f90 ygam.f90 ygam1s.f90)

psh_short(s-wave-short S-Wave/Short MINIMIZE
    SOURCES PsHMain.f90 lu.f90 HylleraasIntegral.f90 HylleraasIntegralRecursion.f90
    PACHUCKI ${pachucki_all})
psh_short(p-wave-short P-Wave/Short MINIMIZE
    SOURCES PsHMain.f90 lu.f90 HylleraasIntegral.f90 HylleraasIntegralRecursion.f90 Direct.f90 Exchange.f90
    PACHUCKI ${pachucki_p})
psh_short(d-wave-short D-Wave/Short MINIMIZE
    SOURCES PsHMain.f90 lu.f90 HylleraasIntegral.f90 Direct.f90 Exchange.f90)

set(general_sources PsHMain.f90 HylleraasIntegral.f90 HylleraasIntegralRecursion.f90
    GeneralAsymptotic/DrakeYan97.f90 GeneralAsymptotic/3j.f90
    GeneralAsymptotic/6j.f90 GeneralAsymptotic/Asymptotic.f90)
psh_short(general-short "General Code/Short-Range/Double Precision"
    SOURCES ${general_sources} PACHUCKI ${pachucki_all})
psh_short(general-short-quad "General Code/Short-Range/Quadruple Precision"
    SOURCES ${general_sources} lu.f90 PACHUCKI ${pachucki_all})
# Asymptotic.f90 includes ModifiedZeta.h from the directory above it.
target_include_directories(general-short-quad PRIVATE "General Code/Short-Range/Quadruple Precision")

psh_long(s-wave-long S-Wave/Long TINYXML RADIAL)
psh_long(p-wave-long P-Wave/Long TINYXML)
psh_long(d-wave-long D-Wave/Long TINYXML)
psh_long(general-long "General Code/Long-Range")

add_executable(text-to-binary "General Code/Text to Binary/Binary.cpp")

add_executable(phase-shift "General Code/Phase Shift/Phase Shift.cpp" S-Wave/Long/tinyxml2.cpp)
psh_common(phase-shift)
target_compile_features(phase-shift PRIVATE cxx_std_17)
target_compile_definitions(phase-shift PRIVATE _CRT_SECURE_NO_WARNINGS)
target_include_directories(phase-shift PRIVATE S-Wave/Long)

if(PSH_USE_MPI)
    add_executable(todd-method "General Code/Todd Method/Energy.f90"
        "General Code/Todd Method/invsg.f90" "General Code/Todd Method/leq1s.f90")
    psh_common(todd-method)
    target_link_libraries(todd-method PRIVATE MPI::MPI_Fortran)
endif()

# The image comparison tools (General Code/Comparison) need DevIL and are not built.
