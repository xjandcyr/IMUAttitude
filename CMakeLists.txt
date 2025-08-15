cmake_minimum_required(VERSION 3.10)
project(IMUAttitude)

# 指定Eigen路径
set(EIGEN3_INCLUDE_DIR "D:/vscode/eigen-3.4.0")

# 添加可执行文件
add_executable(imu_attitude 
    src/imu_attitude.cpp
    src/MahonyAHRS.cpp
    src/MadgwickAHRS.cpp
)

# 包含头文件目录
target_include_directories(imu_attitude PRIVATE 
    ${EIGEN3_INCLUDE_DIR}
    ${PROJECT_SOURCE_DIR}/include  # 添加这一行包含你的头文件目录
)