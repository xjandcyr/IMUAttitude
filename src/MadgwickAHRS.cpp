#include <math.h>
#include "MadgwickAHRS.h"

#define IMU_FILTER_LEN 5

Madgwick::Madgwick()
{
    _handle = new Tmadgwick();
    _handle->q0 = 1.0f;
    _handle->q1 = 0.0f;
    _handle->q2 = 0.0f;
    _handle->q3 = 0.0f;
}

Madgwick::~Madgwick()
{
    delete _handle;
}

void Madgwick::madgwickUpdate(float gyroX, float gyroY, float gyroZ, 
                              float accelX, float accelY, float accelZ,
                              float& qDot_w, float& qDot_x, float& qDot_y, float& qDot_z) 
{
    // 对IMU数据进行均值滤波处理
    static float accelX_buf[IMU_FILTER_LEN] = {0.0f};
    static float accelY_buf[IMU_FILTER_LEN] = {0.0f};
    static float accelZ_buf[IMU_FILTER_LEN] = {0.0f};
    static float gyroX_buf[IMU_FILTER_LEN] = {0.0f};
    static float gyroY_buf[IMU_FILTER_LEN] = {0.0f};
    static float gyroZ_buf[IMU_FILTER_LEN] = {0.0f};

    static int imu_data_index = 0;
    accelX_buf[imu_data_index] = accelX;
    accelY_buf[imu_data_index] = accelY;
    accelZ_buf[imu_data_index] = accelZ;
    gyroX_buf[imu_data_index] = gyroX;
    gyroY_buf[imu_data_index] = gyroY;
    gyroZ_buf[imu_data_index] = gyroZ;
    if (++imu_data_index >= IMU_FILTER_LEN)
    {
        imu_data_index = 0;
    }
    accelX = (accelX_buf[0] + accelX_buf[1] + accelX_buf[2] + accelX_buf[3]) / IMU_FILTER_LEN;
    accelY = (accelY_buf[0] + accelY_buf[1] + accelY_buf[2] + accelY_buf[3]) / IMU_FILTER_LEN;
    accelZ = (accelZ_buf[0] + accelZ_buf[1] + accelZ_buf[2] + accelZ_buf[3]) / IMU_FILTER_LEN;
    // gyroX = (gyroX_buf[0] + gyroX_buf[1] + gyroX_buf[2] + gyroX_buf[3]) / IMU_FILTER_LEN;
    // gyroY = (gyroY_buf[0] + gyroY_buf[1] + gyroY_buf[2] + gyroY_buf[3]) / IMU_FILTER_LEN;
    // gyroZ = (gyroZ_buf[0] + gyroZ_buf[1] + gyroZ_buf[2] + gyroZ_buf[3]) / IMU_FILTER_LEN;


    // 获取当前四元数姿态
    float q0 = _handle->q0;  // 四元数实部
    float q1 = _handle->q1;  // 四元数i分量
    float q2 = _handle->q2;  // 四元数j分量
    float q3 = _handle->q3;  // 四元数k分量

    const float beta = 0.15f;    // 梯度下降收敛系数
    const float dt = 0.01f;     // 采样周期

    // 计算姿态四元数的瞬时变化率
    qDot_w = 0.5f * (-q1 * gyroX - q2 * gyroY - q3 * gyroZ);
    qDot_x = 0.5f * ( q0 * gyroX + q2 * gyroZ - q3 * gyroY);
    qDot_y = 0.5f * ( q0 * gyroY - q1 * gyroZ + q3 * gyroX);
    qDot_z = 0.5f * ( q0 * gyroZ + q1 * gyroY - q2 * gyroX);

    // 加速度计有效时进行梯度补偿
    if (!(accelX == 0.0f && accelY == 0.0f && accelZ == 0.0f)) 
    {
        // 归一化加速度计
        float accelNorm = invSqrt(accelX * accelX + accelY * accelY + accelZ * accelZ);
        accelX *= accelNorm;
        accelY *= accelNorm;
        accelZ *= accelNorm;

        // 预计算重复表达式
        const float _2q0 = 2.0f * q0;
        const float _2q1 = 2.0f * q1;
        const float _2q2 = 2.0f * q2;
        const float _2q3 = 2.0f * q3;
        const float _4q0 = 4.0f * q0;
        const float _4q1 = 4.0f * q1;
        const float _4q2 = 4.0f * q2;
        const float _8q1 = 8.0f * q1;
        const float _8q2 = 8.0f * q2;
        const float q0q0 = q0 * q0;
        const float q1q1 = q1 * q1;
        const float q2q2 = q2 * q2;
        const float q3q3 = q3 * q3;

        // 计算重力对齐的梯度
        // 目标：最小化预测重力方向与实际加速度计方向的误差
        // 以下为∇F = J(q)T * f(q, a)的展开，∇F是目标函数的最速下降方向
        float grad_w = _4q0 * q1q1 + _4q0 * q2q2 + _2q2 * accelX - _2q1 * accelY;
        float grad_x = _4q1 * q3q3 + 4 * q0q0 * q1 - _4q1 + _8q1 * q1q1 + _8q1 * q2q2 - _2q3 * accelX - _2q0 * accelY + _4q1 * accelZ;
        float grad_y = _4q2 * q3q3 + 4 * q0q0 * q2 - _4q2 + _8q2 * q1q1 + _8q2 * q2q2 + _2q0 * accelX - _2q3 * accelY + _4q2 * accelZ;
        float grad_z = 4 * q1q1 * q3 + 4 * q2q2 * q3 - _2q1 * accelX - _2q2 * accelY;

        // 归一化梯度向量
        float gradNorm = invSqrt(grad_w * grad_w + grad_x * grad_x + grad_y * grad_y + grad_z * grad_z);
        grad_w *= gradNorm;
        grad_x *= gradNorm;
        grad_y *= gradNorm;
        grad_z *= gradNorm;

        // 应用梯度补偿
        qDot_w -= beta * grad_w;
        qDot_x -= beta * grad_x;
        qDot_y -= beta * grad_y;
        qDot_z -= beta * grad_z;
    }

    // 积分更新四元数
    q0 += qDot_w * dt;
    q1 += qDot_x * dt;
    q2 += qDot_y * dt;
    q3 += qDot_z * dt;

    // 归一化最终四元数
    float qNorm = invSqrt(q0 * q0 + q1 * q1 + q2 * q2 + q3 * q3);
    q0 *= qNorm;
    q1 *= qNorm;
    q2 *= qNorm;
    q3 *= qNorm;

    // 更新内部状态
    _handle->q0 = q0;
    _handle->q1 = q1;
    _handle->q2 = q2;
    _handle->q3 = q3;
}


void Madgwick::computeAngles(float gyroX, float gyroY, float gyroZ, 
                             float& roll, float& pitch, float& yaw, 
                             float& q0, float& q1, float& q2, float& q3, 
                             float& R11, float& R21, float& R31, float& R32, float& R33)
{
    q0 = _handle->q0;
    q1 = _handle->q1;
    q2 = _handle->q2;
    q3 = _handle->q3;

    R11 = 1 - 2*(q2*q2 + q3*q3);
    R21 = 2*(q1*q2 + q0*q3);
    R31 = 2*(q1*q3 - q0*q2);    // 机器平地静止时，q0接近于1，而q1、q2、q3都是0.00几，所以pitch和-q2的趋势一致
    R32 = 2*(q2*q3 + q0*q1);    // roll和q1的趋势一致

    R33 = 1 - 2*(q1*q1 + q2*q2);

    // R11 = abs(R11) < 0.2 ? 0.2 : R11;
    // R33 = abs(R33) < 0.2 ? 0.2 : R33;

	pitch = asinf(R31);
    // pitch = atan2f(R31, sqrt(R32*R32 + R33*R33)); 
	roll  = atan2f(R32, R33);
	yaw   = atan2f(R21, R11);

    const float dt = 0.01f;     // 采样周期
    // float yaw_rate = (sin(roll) * gyroY + cos(roll) * gyroZ) / cos(pitch) * 57.29578f;
    float yaw_rate = gyroZ / cos(roll) / cos(pitch) * 57.29578f;
    static float modified_yaw = 0.0f;
    modified_yaw += yaw_rate * dt;
    if(modified_yaw > 180.0f)
    {
        modified_yaw -= 360.0f;
    }
    else if(modified_yaw < -180.0f)
    {
        modified_yaw += 360.0f;
    }

	// 转成欧拉角
	roll  *= 57.29578f;
	pitch *= 57.29578f;
	yaw   *= 57.29578f;
}

float Madgwick::invSqrt(float x)
{
    float halfx = 0.5f * x;
    float y = x;
    long i = *(long*)&y;
    i = 0x5f3759df - (i >> 1);
    y = *(float*)&i;
    y = y * (1.5f - (halfx * y * y));
    return y;
}