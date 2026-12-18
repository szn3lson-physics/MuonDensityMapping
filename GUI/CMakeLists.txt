cmake_minimum_required(VERSION 3.16)
project(DetectorApp VERSION 1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

set(CMAKE_AUTOMOC ON)
set(CMAKE_AUTORCC ON)
set(CMAKE_AUTOUIC ON)

# Automatyczne wykrywanie Qt6 lub Qt5
find_package(QT NAMES Qt6 Qt5 REQUIRED COMPONENTS Widgets)
find_package(Qt${QT_VERSION_MAJOR} REQUIRED COMPONENTS Widgets)

# --- W PRZYSZŁOŚCI: Odkomentuj poniższe linie, aby podpiąć CERN ROOT ---
# find_package(ROOT REQUIRED COMPONENTS Core RIO Tree Hist)
# include(${ROOT_USE_FILE})

add_executable(DetectorApp
    src/main.cpp
    src/MainWindow.h
    src/MainWindow.cpp
)

target_link_libraries(DetectorApp PRIVATE
    Qt${QT_VERSION_MAJOR}::Widgets
    # ${ROOT_LIBRARIES}  # <-- Odkomentuj razem z find_package(ROOT)
)

# Ukrycie okna konsoli na Windowsie w wersji produkcyjnej (opcjonalne)
if(WIN32)
    set_target_properties(DetectorApp PROPERTIES WIN32_EXECUTABLE TRUE)
endif()