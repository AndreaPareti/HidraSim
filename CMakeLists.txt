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

# Refresh Git information at build time, including uncommitted changes.
find_package(Git QUIET)
set(generated_dir "${PROJECT_BINARY_DIR}/generated")
set(git_header "${generated_dir}/DREMTubesGitVersion.hh")
add_custom_target(DREMTubesGitVersion
  COMMAND "${CMAKE_COMMAND}" "-DGIT_EXECUTABLE=${GIT_EXECUTABLE}" "-DGIT_HEADER=${git_header}"
          -P "${PROJECT_SOURCE_DIR}/cmake/GenerateGitVersion.cmake"
  WORKING_DIRECTORY "${PROJECT_SOURCE_DIR}"
  BYPRODUCTS "${git_header}"
  VERBATIM)
add_dependencies(DREMTubes DREMTubesGitVersion)
target_include_directories(DREMTubes PRIVATE "${generated_dir}")
target_compile_definitions(DREMTubes PRIVATE DREMTUBES_HAS_GIT_VERSION)

# Geant4 exports its data libraries as name, environment variable and install path.
# Keep the expected installation separate from the directories selected at runtime.
set(dataset_rows "")
foreach(dataset IN LISTS Geant4_DATASETS)
  file(TO_CMAKE_PATH "${Geant4_DATASET_${dataset}_PATH}" dataset_path)
  string(APPEND dataset_rows
    "  {\"${dataset}\", \"${Geant4_DATASET_${dataset}_ENVVAR}\", \"${dataset_path}\"},\n")
endforeach()
file(GENERATE OUTPUT "${generated_dir}/DREMTubesDatasets.inc"
  CONTENT "${dataset_rows}")
target_compile_definitions(DREMTubes PRIVATE DREMTUBES_HAS_DATASET_LIST)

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
