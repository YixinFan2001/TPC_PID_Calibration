cmake_minimum_required(VERSION 3.10)

# Set the project name and version
project(TPCPID VERSION 1.0.0)

# Set the C++ standard
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Find ROOT package
find_package(ROOT REQUIRED COMPONENTS Hist RIO)

# Include ROOT headers
include_directories(${ROOT_INCLUDE_DIRS})

# Source files for HistogramManagerTPC (if it is shared between the two libraries)
set(HISTOGRAMMANAGER_SOURCES 
    ${CMAKE_SOURCE_DIR}/src/HistogramManagerTPC.cpp
)

# Header files for HistogramManagerTPC (if it is shared between the two libraries)
set(HISTOGRAMMANAGER_HEADERS 
    ${CMAKE_SOURCE_DIR}/src/HistogramManagerTPC.h
)

# Source files for TPCPIDQC
set(TPCPIDQC_SOURCES 
    ${HISTOGRAMMANAGER_SOURCES}  # If using shared code
    ${CMAKE_SOURCE_DIR}/src/TPCPIDQC.cpp
)

# Header files for TPCPIDQC
set(TPCPIDQC_HEADERS 
    ${HISTOGRAMMANAGER_HEADERS}  # If using shared code
    ${CMAKE_SOURCE_DIR}/src/TPCPIDQC.h
)

# Source files for TPCPIDBBFIT
set(TPCPIDBBFIT_SOURCES 
    ${HISTOGRAMMANAGER_SOURCES}  # If using shared code
    ${CMAKE_SOURCE_DIR}/src/TPCPIDBBFIT.cpp
)

# Header files for TPCPIDBBFIT
set(TPCPIDBBFIT_HEADERS 
    ${HISTOGRAMMANAGER_HEADERS}  # If using shared code
    ${CMAKE_SOURCE_DIR}/src/TPCPIDBBFIT.h
)

# Source files for TPCPIDSN
set(TPCPIDSN_SOURCES 
    ${HISTOGRAMMANAGER_SOURCES}  # If using shared code
    ${CMAKE_SOURCE_DIR}/src/TPCPIDSN.cpp
)

# Header files for TPCPIDSN
set(TPCPIDSN_HEADERS 
    ${HISTOGRAMMANAGER_HEADERS}  # If using shared code
    ${CMAKE_SOURCE_DIR}/src/TPCPIDSN.h
)

# Create the shared library for TPCPIDQC
add_library(TPCPIDQC SHARED ${TPCPIDQC_SOURCES})

# Create the shared library for TPCPIDBBFIT
add_library(TPCPIDBBFIT SHARED ${TPCPIDBBFIT_SOURCES})

# Create the shared library for TPCPIDSN
add_library(TPCPIDSN SHARED ${TPCPIDSN_SOURCES})

# Link against ROOT libraries
target_link_libraries(TPCPIDQC PUBLIC ${ROOT_LIBRARIES})
target_link_libraries(TPCPIDBBFIT PUBLIC ${ROOT_LIBRARIES})
target_link_libraries(TPCPIDSN PUBLIC ${ROOT_LIBRARIES})

# Specify include directories for each target (e.g., headers specific to each library)
target_include_directories(TPCPIDQC PUBLIC ${CMAKE_SOURCE_DIR}/src)
target_include_directories(TPCPIDBBFIT PUBLIC ${CMAKE_SOURCE_DIR}/src)
target_include_directories(TPCPIDSN PUBLIC ${CMAKE_SOURCE_DIR}/src)

# Optional: Set library version for both libraries
set_target_properties(TPCPIDQC PROPERTIES VERSION 1.0.0 SOVERSION 1)
set_target_properties(TPCPIDBBFIT PROPERTIES VERSION 1.0.0 SOVERSION 1)
set_target_properties(TPCPIDSN PROPERTIES VERSION 1.0.0 SOVERSION 1)

# Specify output directory for the shared libraries
set_target_properties(TPCPIDQC PROPERTIES
    LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib
)
set_target_properties(TPCPIDBBFIT PROPERTIES
    LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib
)
set_target_properties(TPCPIDSN PROPERTIES
    LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib
)
