//=============================================================================================
// MahonyAHRS.c
//=============================================================================================
//
// Madgwick's implementation of Mayhony's AHRS algorithm.
// See: http://www.x-io.co.uk/open-source-imu-and-ahrs-algorithms/
//
// From the x-io website "Open-source resources available on this website are
// provided under the GNU General Public Licence unless an alternative licence
// is provided in source."
//
// Date			Author			Notes
// 29/09/2011	SOH Madgwick    Initial release
// 02/10/2011	SOH Madgwick	Optimised for reduced CPU load
//
// Algorithm paper:
// http://ieeexplore.ieee.org/xpl/login.jsp?tp=&arnumber=4608934&url=http%3A%2F%2Fieeexplore.ieee.org%2Fstamp%2Fstamp.jsp%3Ftp%3D%26arnumber%3D4608934


#include "MahonyAHRS.h"
#include <math.h>
#include <iostream>

#define SAMPLE_FREQ	100.0f
#define KpDef	(0.00f)	
#define KiDef	(0.001f)	


Mahony::Mahony()
{
	Kp = KpDef;	// proportional gain (Kp)
	Ki = KiDef;	// integral gain (Ki)
	q0 = 1.0f;
	q1 = 0.0f;
	q2 = 0.0f;
	q3 = 0.0f;
	integralFBx = 0.0f;
	integralFBy = 0.0f;
	integralFBz = 0.0f;
	invSampleFreq = 1.0f / SAMPLE_FREQ;
}

void Mahony::updateIMU(float gx, float gy, float gz, float ax, float ay, float az)
{
	float recipNorm;
	float vx, vy, vz;
	float ex, ey, ez;
	float qa, qb, qc;
	float wx, wy, wz;

	// Compute feedback only if accelerometer measurement valid
	// (avoids NaN in accelerometer normalisation)
	if(!((ax == 0.0f) && (ay == 0.0f) && (az == 0.0f)))
	{
		// 将加速度向量缩放到单位长度，仅保留方向信息
		recipNorm = invSqrt(ax * ax + ay * ay + az * az);
		ax *= recipNorm;
		ay *= recipNorm;
		az *= recipNorm;

		// 根据当前姿态四元数计算载体坐标系下的重力向量
		vx = 2*(q1*q3 - q0*q2);
		vy = 2*(q2*q3 + q0*q1);
		vz = q0*q0 - q1*q1 - q2*q2 + q3*q3;

		// 误差向量反映估计的重力与实际重力之间的偏差，用于修正陀螺仪
		ex = (ay * vz - az * vy);
		ey = (az * vx - ax * vz);
		ez = (ax * vy - ay * vx);

		// Compute and apply integral feedback if enabled
		if(Ki > 0.0f)
		{
			// integral error scaled by Ki
			integralFBx += Ki * ex * invSampleFreq;
			integralFBy += Ki * ey * invSampleFreq;
			integralFBz += Ki * ez * invSampleFreq;
		}
		else
		{
			integralFBx = 0.0f;	// prevent integral windup
			integralFBy = 0.0f;
			integralFBz = 0.0f;
		}

		// Apply proportional feedback
		wx = gx + Kp * ex + integralFBx;
		wy = gy + Kp * ey + integralFBy;
		wz = gz + Kp * ez + integralFBz;
	}

	// Integrate rate of change of quaternion
	wx *= (0.5f * invSampleFreq);		// pre-multiply common factors
	wy *= (0.5f * invSampleFreq);
	wz *= (0.5f * invSampleFreq);
	qa = q0;
	qb = q1;
	qc = q2;
	q0 += (-qb * wx - qc * wy - q3 * wz);
	q1 += (qa * wx + qc * wz - q3 * wy);
	q2 += (qa * wy - qb * wz + q3 * wx);
	q3 += (qa * wz + qb * wy - qc * wx);

	// Normalise quaternion
	recipNorm = invSqrt(q0 * q0 + q1 * q1 + q2 * q2 + q3 * q3);
	q0 *= recipNorm;
	q1 *= recipNorm;
	q2 *= recipNorm;
	q3 *= recipNorm;
}

float Mahony::invSqrt(float x)
{
	float halfx = 0.5f * x;
	union { float f; long l; } i;
	i.f = x;
	i.l = 0x5f3759df - (i.l >> 1);
	float y = i.f;
	y = y * (1.5f - (halfx * y * y));
	y = y * (1.5f - (halfx * y * y));
	return y;
}

//-------------------------------------------------------------------------------------------

void Mahony::computeAngles(float& roll, float& pitch, float& yaw)
{
	float R11 = 1 - 2*(q2*q2 + q3*q3);
    float R21 = 2*(q1*q2 + q0*q3);
    float R31 = 2*(q1*q3 - q0*q2);
    float R32 = 2*(q2*q3 + q0*q1);
    float R33 = 1 - 2*(q1*q1 + q2*q2);
	pitch = asinf(-R31);
	roll  = atan2f(R32, R33);
	yaw   = atan2f(R21, R11);

	// float sinp = 2.0f*(q0*q2 - q3*q1);
	// if(fabs(sinp) >= 1.0f){
	// 	pitch = copysignf(3.1415926f, sinp); // 强制为±90°
	// }else{
	// 	pitch = asinf(sinp);
	// }

	// 弧度转角度
	roll  *= 57.29578f;
	pitch *= 57.29578f;
	yaw   *= 57.29578f;
}
