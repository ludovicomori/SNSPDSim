cmake_minimum_required(VERSION 3.16)
project(RISQTutorial)

find_package(G4CMP REQUIRED)
find_package(Geant4 REQUIRED ui_all vis_all)
include(${Geant4_USE_FILE})

include_directories(${CMAKE_CURRENT_SOURCE_DIR}/include)
include_directories(${G4CMP_INCLUDE_DIRS})

set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)

set(RISQTutorial_SOURCES
    ${CMAKE_CURRENT_SOURCE_DIR}/src/RISQTutorialActionInitialization.cc
    ${CMAKE_CURRENT_SOURCE_DIR}/src/RISQTutorialSteppingAction.cc
    ${CMAKE_CURRENT_SOURCE_DIR}/src/RISQTutorialRunAction.cc
    ${CMAKE_CURRENT_SOURCE_DIR}/src/RISQTutorialConfigManager.cc
    ${CMAKE_CURRENT_SOURCE_DIR}/src/RISQTutorialConfigMessenger.cc
    ${CMAKE_CURRENT_SOURCE_DIR}/src/RISQTutorialDetectorConstruction.cc
    ${CMAKE_CURRENT_SOURCE_DIR}/src/RISQTutorialPrimaryGeneratorAction.cc
    ${CMAKE_CURRENT_SOURCE_DIR}/src/RISQTutorialSensitivity.cc
    ${CMAKE_CURRENT_SOURCE_DIR}/src/RISQTutorialQubitHousing.cc
    ${CMAKE_CURRENT_SOURCE_DIR}/src/RISQTutorialPad.cc
    ${CMAKE_CURRENT_SOURCE_DIR}/src/RISQTutorialTransmissionLine.cc
    ${CMAKE_CURRENT_SOURCE_DIR}/src/RISQTutorialResonatorAssembly.cc
    ${CMAKE_CURRENT_SOURCE_DIR}/src/RISQTutorialStraightFluxLine.cc
    ${CMAKE_CURRENT_SOURCE_DIR}/src/RISQTutorialCornerFluxLine.cc
    ${CMAKE_CURRENT_SOURCE_DIR}/src/RISQTutorialPhysicsList.cc
)

add_library(RISQTutorialLib SHARED ${RISQTutorial_SOURCES})
set_target_properties(RISQTutorialLib PROPERTIES OUTPUT_NAME g4cmpRISQTutorial)
target_link_libraries(RISQTutorialLib ${G4CMP_LIBRARIES} ${Geant4_LIBRARIES})

add_executable(RISQTutorial RISQTutorial.cc)
target_link_libraries(RISQTutorial RISQTutorialLib)

install(TARGETS RISQTutorialLib DESTINATION lib)
install(TARGETS RISQTutorial DESTINATION bin)
