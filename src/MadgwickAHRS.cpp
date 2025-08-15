#include <math.h>
#include "MadgwickAHRS.h"

#define MADGWICK_BETA           0.5f
#define MADGWICK_SAMPLE_RATE    100.0f

Madgwick::Madgwick()
{
    _handle = new Tmadgwick();
    _handle->beta = MADGWICK_BETA;
    _handle->sample_freq = MADGWICK_SAMPLE_RATE;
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
                              float accelX, float accelY, float accelZ) 
{
    // 获取当前状态
    float q_w = _handle->q0;  // 四元数实部
    float q_x = _handle->q1;  // 四元数i分量
    float q_y = _handle->q2;  // 四元数j分量
    float q_z = _handle->q3;  // 四元数k分量
    const float beta = _handle->beta;                           // 梯度下降收敛系数
    const float invSampleFreq = 1.0f / _handle->sample_freq;    // 采样周期倒数

    // 计算陀螺仪导数的四元数（无补偿）
    float qDot_w = 0.5f * (-q_x * gyroX - q_y * gyroY - q_z * gyroZ);
    float qDot_x = 0.5f * ( q_w * gyroX + q_y * gyroZ - q_z * gyroY);
    float qDot_y = 0.5f * ( q_w * gyroY - q_x * gyroZ + q_z * gyroX);
    float qDot_z = 0.5f * ( q_w * gyroZ + q_x * gyroY - q_y * gyroX);

    // 加速度计有效时进行梯度补偿
    if (!(accelX == 0.0f && accelY == 0.0f && accelZ == 0.0f)) 
    {
        // 内联归一化加速度计（避免函数调用）
        float accelNorm = invSqrt(accelX * accelX + accelY * accelY + accelZ * accelZ);
        accelX *= accelNorm;
        accelY *= accelNorm;
        accelZ *= accelNorm;

        // 预计算重复表达式
        const float q_w_2 = 2.0f * q_w;
        const float q_x_2 = 2.0f * q_x;
        const float q_y_2 = 2.0f * q_y;
        const float q_z_2 = 2.0f * q_z;
        const float q_x_4 = 4.0f * q_x;
        const float q_y_4 = 4.0f * q_y;
        const float q_w_sq = q_w * q_w;
        const float q_x_sq = q_x * q_x;
        const float q_y_sq = q_y * q_y;
        const float q_z_sq = q_z * q_z;

        // 计算重力对齐的梯度
        // 目标：最小化预测重力方向与实际加速度计方向的误差
        float grad_w = q_w_2 * q_y_sq + q_y_2 * accelX + q_w_2 * q_x_sq - q_x_2 * accelY;
        float grad_x = q_x_4 * q_z_sq - q_z_2 * accelX + 4 * q_w_sq * q_x - q_w_2 * accelY - q_x_4 + 8 * q_x * q_x_sq + 8 * q_x * q_y_sq + q_x_4 * accelZ;
        float grad_y = 4 * q_w_sq * q_y + q_w_2 * accelX + q_y_4 * q_z_sq - q_z_2 * accelY - q_y_4 + 8 * q_y * q_x_sq + 8 * q_y * q_y_sq + q_y_4 * accelZ;
        float grad_z = 4 * q_x_sq * q_z - q_x_2 * accelX + 4 * q_y_sq * q_z - q_y_2 * accelY;

        // 内联归一化梯度向量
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
    q_w += qDot_w * invSampleFreq;
    q_x += qDot_x * invSampleFreq;
    q_y += qDot_y * invSampleFreq;
    q_z += qDot_z * invSampleFreq;

    // 归一化最终四元数
    float qNorm = invSqrt(q_w * q_w + q_x * q_x + q_y * q_y + q_z * q_z);
    q_w *= qNorm;
    q_x *= qNorm;
    q_y *= qNorm;
    q_z *= qNorm;

    // 更新内部状态
    _handle->q0 = q_w;
    _handle->q1 = q_x;
    _handle->q2 = q_y;
    _handle->q3 = q_z;
}

// void Madgwick::madgwickUpdate(float gx, float gy, float gz, float ax, float ay, float az)
// {
//     float q0 = _handle->q0;
//     float q1 = _handle->q1;
//     float q2 = _handle->q2;
//     float q3 = _handle->q3;
//     float beta = _handle->beta;
//     float sampleFreq = _handle->sample_freq;
//     float recipNorm;
//     float s0, s1, s2, s3;
//     float qDot1, qDot2, qDot3, qDot4;
//     float _2q0, _2q1, _2q2, _2q3, _4q0, _4q1, _4q2 , _8q1, _8q2, q0q0, q1q1, q2q2, q3q3;

//     // Rate of change of quaternion from gyroscope
//     qDot1 = 0.5f * (-q1 * gx - q2 * gy - q3 * gz);
//     qDot2 = 0.5f * (q0 * gx + q2 * gz - q3 * gy);
//     qDot3 = 0.5f * (q0 * gy - q1 * gz + q3 * gx);
//     qDot4 = 0.5f * (q0 * gz + q1 * gy - q2 * gx);

//     // Compute feedback only if accelerometer measurement valid (avoids NaN in accelerometer normalisation)
//     if (!((ax == 0.0f) && (ay == 0.0f) && (az == 0.0f))) {

//         // Normalise accelerometer measurement
//         recipNorm = invSqrt(ax * ax + ay * ay + az * az);
//         ax *= recipNorm;
//         ay *= recipNorm;
//         az *= recipNorm;

//         // Auxiliary variables to avoid repeated arithmetic
//         _2q0 = 2.0f * q0;
//         _2q1 = 2.0f * q1;
//         _2q2 = 2.0f * q2;
//         _2q3 = 2.0f * q3;
//         _4q0 = 4.0f * q0;
//         _4q1 = 4.0f * q1;
//         _4q2 = 4.0f * q2;
//         _8q1 = 8.0f * q1;
//         _8q2 = 8.0f * q2;
//         q0q0 = q0 * q0;
//         q1q1 = q1 * q1;
//         q2q2 = q2 * q2;
//         q3q3 = q3 * q3;

//         // Gradient decent algorithm corrective step
//         s0 = _4q0 * q2q2 + _2q2 * ax + _4q0 * q1q1 - _2q1 * ay;
//         s1 = _4q1 * q3q3 - _2q3 * ax + 4.0f * q0q0 * q1 - _2q0 * ay - _4q1 + _8q1 * q1q1 + _8q1 * q2q2 + _4q1 * az;
//         s2 = 4.0f * q0q0 * q2 + _2q0 * ax + _4q2 * q3q3 - _2q3 * ay - _4q2 + _8q2 * q1q1 + _8q2 * q2q2 + _4q2 * az;
//         s3 = 4.0f * q1q1 * q3 - _2q1 * ax + 4.0f * q2q2 * q3 - _2q2 * ay;
//         recipNorm = invSqrt(s0 * s0 + s1 * s1 + s2 * s2 + s3 * s3); // normalise step magnitude
//         s0 *= recipNorm;
//         s1 *= recipNorm;
//         s2 *= recipNorm;
//         s3 *= recipNorm;

//         // Apply feedback step
//         qDot1 -= beta * s0;
//         qDot2 -= beta * s1;
//         qDot3 -= beta * s2;
//         qDot4 -= beta * s3;
//     }

//     // Integrate rate of change of quaternion to yield quaternion
//     q0 += qDot1 * (1.0f / sampleFreq);
//     q1 += qDot2 * (1.0f / sampleFreq);
//     q2 += qDot3 * (1.0f / sampleFreq);
//     q3 += qDot4 * (1.0f / sampleFreq);

//     // Normalise quaternion
//     recipNorm = invSqrt(q0 * q0 + q1 * q1 + q2 * q2 + q3 * q3);
//     q0 *= recipNorm;
//     q1 *= recipNorm;
//     q2 *= recipNorm;
//     q3 *= recipNorm;

//     _handle->q0 = q0;
//     _handle->q1 = q1;
//     _handle->q2 = q2;
//     _handle->q3 = q3;
// }

void Madgwick::computeAngles(float& roll, float& pitch, float& yaw)
{
    float q0 = _handle->q0;
    float q1 = _handle->q1;
    float q2 = _handle->q2;
    float q3 = _handle->q3;

	float R11 = 1 - 2*(q2*q2 + q3*q3);
    float R21 = 2*(q1*q2 + q0*q3);
    float R31 = 2*(q1*q3 - q0*q2);
    float R32 = 2*(q2*q3 + q0*q1);
    float R33 = 1 - 2*(q1*q1 + q2*q2);
	pitch = asinf(-R31);
	roll  = atan2f(R32, R33);
	yaw   = atan2f(R21, R11);

	// 转成欧拉角
	roll *= 57.29578f;
	pitch *= 57.29578f;
	yaw *= 57.29578f;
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