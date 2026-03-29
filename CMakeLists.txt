cmake_minimum_required(VERSION 3.20)
project(biodiversity_boids CXX)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(OpenGL REQUIRED)
find_package(glfw3  REQUIRED)
find_package(glad   REQUIRED)
find_package(CURL   REQUIRED)
find_package(nlohmann_json REQUIRED)
find_package(Threads REQUIRED)

add_executable(biodiversity_boids src/main.cpp)

target_compile_options(biodiversity_boids PRIVATE
    -Wall -Wextra -O3 -arch arm64)

target_link_libraries(biodiversity_boids PRIVATE
    OpenGL::GL
    glfw
    glad::glad
    CURL::libcurl
    nlohmann_json::nlohmann_json
    Threads::Threads)

enable_testing()
add_test(NAME cli_help COMMAND biodiversity_boids --help)
set_tests_properties(cli_help PROPERTIES
    PASS_REGULAR_EXPRESSION "Usage:"
)
