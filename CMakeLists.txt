##**************************************************
## \file CMakeLists.txt
## \brief: CMakeLists of DREMTubes project
## \author: Lorenzo Pezzotti (CERN EP-SFT-sim) @lopezzot
## \start date: 7 July 2021
##**************************************************

# Setup the project
#
cmake_minimum_required(VERSION 3.8...3.18)
if(${CMAKE_VERSION} VERSION_LESS 3.12)
    cmake_policy(VERSION ${CMAKE_MAJOR_VERSION}.${CMAKE_MINOR_VERSION})
endif()
project(G4DREMTubes)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Find Geant4 package, activating all available UI and Vis drivers by default
#
option(WITH_GEANT4_UIVIS "Build example with Geant4 UI and Vis drivers" ON)
if(WITH_GEANT4_UIVIS)
  find_package(Geant4 REQUIRED ui_all vis_all)
else()
  find_package(Geant4 REQUIRED)
endif()
find_package(nlohmann_json 3.2.0 REQUIRED)

# Setup Geant4 include directories and prohect include directories
#
include(${Geant4_USE_FILE})
include_directories(${PROJECT_SOURCE_DIR}/include)

# Locate project source and headers
#
file(GLOB sources ${PROJECT_SOURCE_DIR}/src/*.cc)
file(GLOB headers ${PROJECT_SOURCE_DIR}/include/*.hh)

# Add the executable and link it to the Geant4 libraries
#
add_executable(DREMTubes DREMTubes.cc ${sources} ${headers})
target_link_libraries(DREMTubes ${Geant4_LIBRARIES} nlohmann_json::nlohmann_json)

# Embed the source revision in the executable. Check on every build so commits
# and local edits are noticed without having to reconfigure CMake.
find_package(Git QUIET)
set(DREMTubes_GIT_HEADER "${PROJECT_BINARY_DIR}/generated/DREMTubesGitVersion.hh")
add_custom_target(DREMTubesGitVersion
  COMMAND "${CMAKE_COMMAND}"
    "-DDREMTUBES_SOURCE_DIR=${PROJECT_SOURCE_DIR}"
    "-DDREMTUBES_GIT_HEADER=${DREMTubes_GIT_HEADER}"
    "-DGIT_EXECUTABLE=${GIT_EXECUTABLE}"
    -P "${PROJECT_SOURCE_DIR}/cmake/GenerateGitVersion.cmake"
  BYPRODUCTS "${DREMTubes_GIT_HEADER}"
  VERBATIM
  )
add_dependencies(DREMTubes DREMTubesGitVersion)
target_include_directories(DREMTubes PRIVATE "${PROJECT_BINARY_DIR}/generated")
target_compile_definitions(DREMTubes PRIVATE DREMTUBES_HAS_GIT_VERSION)

# Copy all scripts to the build directory 
#
set(DREMTubes_SCRIPTS
  DREMTubes_gui.mac
  DREMTubes_init_vis.mac
  DREMTubes_run.mac
  )

foreach(_script ${DREMTubes_SCRIPTS})
  configure_file(
    ${PROJECT_SOURCE_DIR}/${_script}
    ${PROJECT_BINARY_DIR}/${_script}
    COPYONLY
    )
endforeach()

#For internal Geant4 use 
#
add_custom_target(G4DREMTubes DEPENDS G4EMTubes)

# Install the executable to 'bin' directory under CMAKE_INSTALL_PREFIX
#
install(TARGETS DREMTubes DESTINATION bin)

##**************************************************

# The production digitizer can also be built independently of Geant4.
option(WITH_SIPM_DIGITIZER "Build the offline SiPM digitizer" OFF)
if(WITH_SIPM_DIGITIZER)
  enable_testing()
  add_subdirectory(digitization)
endif()

include(CTest)
if(BUILD_TESTING)
  add_executable(sd_timing_tests tests/SDTimingTests.cc
    src/DREMTubesCalorimeterSD.cc src/DREMTubesCalorimeterHit.cc
    src/DREMTubesSignalHelper.cc)
  target_link_libraries(sd_timing_tests ${Geant4_LIBRARIES})
  add_test(NAME HidraSDTiming COMMAND sd_timing_tests)
endif()
