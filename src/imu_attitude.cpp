#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <string>
#include <sstream>
#include "MahonyAHRS.h"
#include "MadgwickAHRS.h"

struct TimuBias
{
    float acc_x_bias;
    float acc_y_bias;
    float acc_z_bias;
    float gyro_x_bias;
    float gyro_y_bias;
    float gyro_z_bias;
};

TimuBias g_imu_bias;
bool g_is_start_calc_attitude = false;


// 原始数据转换函数
void convertSensorData(int16_t rawAccX, int16_t rawAccY, int16_t rawAccZ,
                       int16_t rawGyroX, int16_t rawGyroY, int16_t rawGyroZ,
                       float& accX, float& accY, float& accZ,
                       float& gyroX, float& gyroY, float& gyroZ) 
{
    // 加速度转换 (±2g量程，16384 LSB/g -> 9.8 m/s²)
    const float accelScale = 16384.0f;
    accX = rawAccX / accelScale;
    accY = rawAccY / accelScale;
    accZ = rawAccZ / accelScale;
    
    // 陀螺仪转换 (±250dps量程，131 LSB/°/s -> rad/s)
    const float gyroScale = (3.1415926f / 180.0f) / 131.072f;
    gyroX = rawGyroX * gyroScale;
    gyroY = rawGyroY * gyroScale;
    gyroZ = rawGyroZ * gyroScale;
}

void calcImuBias(float gx, float gy, float gz, float ax, float ay, float az, TimuBias& imu_bias)
{
    // 取前100个数据计算bias
    static int imu_bias_count = 0;
    if (imu_bias_count < 100) 
    {
        imu_bias.acc_x_bias += ax;
        imu_bias.acc_y_bias += ay;
        imu_bias.acc_z_bias += az;
        imu_bias.gyro_x_bias += gx;
        imu_bias.gyro_y_bias += gy;
        imu_bias.gyro_z_bias += gz;
        imu_bias_count++;
    }
    else
    {
        g_imu_bias.acc_x_bias /= 100;
        g_imu_bias.acc_y_bias /= 100;
        g_imu_bias.acc_z_bias /= 100;
        g_imu_bias.gyro_x_bias /= 100;
        g_imu_bias.gyro_y_bias /= 100;
        g_imu_bias.gyro_z_bias /= 100;
        imu_bias_count = 0;
        g_is_start_calc_attitude = true;
    }
}

int main() {
    // 打开数据文件
    std::ifstream file("../data/pitch_stair_angle/imu_attitude.txt");
    if (!file.is_open()) {
        std::cerr << "无法打开数据文件！" << std::endl;
        return 1;
    }
    
    Mahony mahonyFilter;
    Madgwick madgwickFilter;
    
    // 创建结果文件
    std::ofstream outFile("../py/attitude_output.csv");
    outFile << "Roll(deg),Pitch(deg),Yaw(deg),q0,q1,q2,q3,R11,R21,R31,R32,R33,qDot_w,qDot_x,qDot_y,qDot_z\n";

    
    // 逐行处理数据
    std::string line;
    while (std::getline(file, line))
    {
        std::istringstream iss(line);
        int16_t accX, accY, accZ, gyroX, gyroY, gyroZ;
        
        // 解析原始数据
        if (!(iss >> accX >> accY >> accZ >> gyroX >> gyroY >> gyroZ)) {
            std::cerr << "Data format error: " << line << std::endl;
            continue;
        }
        
        // 转换物理单位
        float ax, ay, az, gx, gy, gz;
        convertSensorData(accX, accY, accZ, gyroX, gyroY, gyroZ, 
                          ax, ay, az, gx, gy, gz);
        
        // // 计算IMU bias
        // if(!g_is_start_calc_attitude)
        // {
        //     calcImuBias(gx, gy, gz, ax, ay, az, g_imu_bias);
        // }
        // else
        // {
        //     gx -= g_imu_bias.gyro_x_bias;
        //     gy -= g_imu_bias.gyro_y_bias;
        //     gz -= g_imu_bias.gyro_z_bias;
        //     ax -= g_imu_bias.acc_x_bias;
        //     ay -= g_imu_bias.acc_y_bias;

            // 更新姿态解算
            // mahonyFilter.updateIMU(gx, gy, gz, ax, ay, az);
            float qDot_w, qDot_x, qDot_y, qDot_z;
            madgwickFilter.madgwickUpdate(gx, gy, gz, ax, ay, az, qDot_w, qDot_x, qDot_y, qDot_z);

            float roll, pitch, yaw, q0, q1, q2, q3, R11, R21, R31, R32, R33;
            // mahonyFilter.computeAngles(roll, pitch, yaw);
            madgwickFilter.computeAngles(gx, gy, gz, roll, pitch, yaw, q0, q1, q2, q3, R11, R21, R31, R32, R33);

            
            // 获取欧拉角（度数）
            outFile << roll << "," << pitch << "," << yaw << "," 
            << q0 << "," << q1 << "," << q2 << "," << q3 << "," 
            << R11 << "," << R21 << "," << R31 << "," << R32 << "," << R33 << ","
            << qDot_w << "," << qDot_x << "," << qDot_y << "," << qDot_z << "\n";

        // }
    }
    
    file.close();
    return 0;
}