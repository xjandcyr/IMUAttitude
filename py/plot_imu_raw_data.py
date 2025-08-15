import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
import traceback
import time

class IMUAttitudeEstimator:
    def __init__(self, kp_rp=0.8, ki=0.0005, freq=100):
        """
        参数:
            kp_rp: 横滚/俯仰比例增益
            ki: 积分增益
            freq: 采样频率 (Hz)
        """
        self.kp_rp = kp_rp    # 横滚/俯仰比例增益
        self.ki = ki          # 积分增益
        self.dt = 1.0 / freq
        self.beta = 0.01       # 滤波器增益
        
        # 初始化状态
        self.q = np.array([1.0, 0.0, 0.0, 0.0])  # [w, x, y, z] 四元数
        self.integralFB = np.array([0.0, 0.0, 0.0])

    def quaternion_multiply(self, q, p):
        """
        四元数乘法
        :param q: 四元数 [w, x, y, z]
        :param p: 四元数 [w, x, y, z]
        :return: 乘积 q * p
        """
        w0, x0, y0, z0 = q
        w1, x1, y1, z1 = p
        return np.array([
            w0*w1 - x0*x1 - y0*y1 - z0*z1,
            w0*x1 + x0*w1 + y0*z1 - z0*y1,
            w0*y1 - x0*z1 + y0*w1 + z0*x1,
            w0*z1 + x0*y1 - y0*x1 + z0*w1
        ], dtype=np.float32)
    
    def compute_dcm(self):
        """
        计算当前方向余弦矩阵
        :return: 方向余弦矩阵 (3x3)
        """
        w, x, y, z = self.q
        return np.array([
            [1 - 2*(y**2 + z**2),   2*(x*y - w*z),       2*(x*z + w*y)      ],
            [2*(x*y + w*z),         1 - 2*(x**2 + z**2), 2*(y*z - w*x)      ],
            [2*(x*z - w*y),         2*(y*z + w*x),       1 - 2*(x**2 + y**2)]
        ], dtype=np.float32)
        
    def update(self, gyro, accel):
        """
        更新姿态滤波器
        :param gyro: 陀螺仪数据 (度/秒) [x, y, z]
        :param accel: 加速度计数据 (g) [x, y, z]
        """
        
        # 2. 加速度计数据归一化
        if np.linalg.norm(accel) < 1e-6:
            return  # 避免除以零
        accel_norm = accel / np.linalg.norm(accel)
        
        # 3. 计算当前重力方向 (机体系)
        w, x, y, z = self.q
        gravity_body = np.array([
            2*(x*z - w*y),
            2*(y*z + w*x),
            w*w - x*x - y*y + z*z
        ])
        
        # 4. 计算加速度计误差补偿
        error = np.cross(accel_norm, gravity_body)
        
        # 5. 陀螺仪数据补偿
        gyro_comp = gyro + self.beta * error
        
        # 6. 四元数更新 (旋转速率积分)
        p = np.insert(gyro_comp, 0, 0)  # [0, wx, wy, wz]
        q_dot = 0.5 * self.quaternion_multiply(self.q, p)
        self.q += q_dot * self.dt
        
        # 7. 四元数归一化
        self.q /= np.linalg.norm(self.q)

    def get_euler_angles(self):
        """
        计算当前欧拉角
        :return: 横滚roll, 俯仰pitch, 航向yaw (弧度)
        """
        T = self.compute_dcm()
        
        # 方向余弦矩阵元素
        T12, T22 = T[0, 1], T[1, 1]
        T31, T32, T33 = T[2, 0], T[2, 1], T[2, 2]
        
        
        # 计算欧拉角
        roll = np.arctan2(-T31, T33)     # 横滚角 (x轴旋转)
        pitch = np.arcsin(np.clip(T32, -1, 1))  # 俯仰角 (y轴旋转)
        yaw = np.arctan2(T12, T22)       # 航向角 (z轴旋转)

        roll_deg = np.degrees(roll)
        pitch_deg = np.degrees(pitch)
        yaw_deg = np.degrees(yaw)
        
        return pitch_deg, roll_deg, yaw_deg
    
    def get_attitude(self, degrees=True):
        """
        获取欧拉角姿态 (俯仰角、横滚角、航向角)
        
        参数:
            degrees: 是否返回角度制 (默认为True)
            
        返回:
            (pitch, roll, yaw) 欧拉角 (俯仰角、横滚角、航向角)
        """
        w, x, y, z = self.q
        
        # 计算方向余弦矩阵元素 (根据公式图片)
        c11 = w*w + x*x - y*y - z*z
        c12 = 2.0 * (x*y - w*z)
        c13 = 2.0 * (x*z + w*y)
        c21 = 2.0 * (x*y + w*z)
        c22 = w*w - x*x + y*y - z*z
        c23 = 2.0 * (y*z - w*x)
        c31 = 2.0 * (x*z - w*y)
        c32 = 2.0 * (y*z + w*x)
        c33 = w*w - x*x - y*y + z*z
        
        # 计算欧拉角 (根据公式图片)
        # 俯仰角 (pitch) θ = arcsin(T32)
        pitch = np.arcsin(c32)
        
        # 横滚角 (roll) φ = arctan2(-T31, T33)
        roll = np.arctan2(-c31, c33)
        
        # 航向角 (yaw) ψ = arctan2(T12, T22)
        yaw = np.arctan2(c12, c22)
        
        if degrees:
            roll = np.degrees(roll)
            pitch = np.degrees(pitch)
            yaw = np.degrees(yaw)
        
        return roll, pitch, yaw

def convert_lsb_to_si(raw_data, is_accel=True, calib_offset=None, calib_scale=None):
    """
    将原始LSB数据转换为物理量，带校准参数
    
    参数:
        raw_data: 原始数据 (LSB)
        is_accel: 是否为加速度计数据 (True:加速度计; False:陀螺仪)
        calib_offset: 校准偏移量 [x, y, z]
        calib_scale: 校准比例因子 [x, y, z]
        
    返回:
        转换后的物理量 (加速度: g; 陀螺仪: rad/s)
    """
    # 应用校准偏移量
    if calib_offset is not None:
        calibrated = raw_data - calib_offset
    else:
        calibrated = raw_data
    
    # 应用校准比例因子
    if calib_scale is not None:
        calibrated = calibrated * calib_scale
    
    if is_accel:
        # 加速度计: ±2g, 16位有符号整数
        return calibrated * (2.0 / 32768.0)
    else:
        # 陀螺仪: ±250 dps
        dps = calibrated * (250.0 / 32768.0)
        return dps * (np.pi / 180.0)

def process_imu_data(input_path, estimator=None):
    input_path = Path(input_path)
    if not input_path.is_file():
        print(f"错误: 文件不存在 - {input_path}")
        return [], [], [], []
    
    # 存储结果的列表
    pitch_angles, roll_angles, yaw_angles = [], [], []
    accel_data, gyro_data = [], []
    
    # 创建姿态估计器
    if estimator is None:
        print("使用简化版姿态估计器: kp_rp=0.8, ki=0.0005, freq=100Hz")
        estimator = IMUAttitudeEstimator(kp_rp=0.8, ki=0.0005, freq=100)
    
    try:
        with open(input_path, 'r') as file:
            line_count = 0
            extracted_count = 0
            start_time = time.time()
            
            print(f"开始处理文件: {input_path}")
            
            for line in file:
                line_count += 1
                # 跳过空行和注释行
                if not line.strip() or line.strip().startswith('#'):
                    continue
                
                # 分割行数据
                parts = line.strip().split(',')
                if len(parts) < 6:
                    # 尝试空格分隔
                    parts = line.split()
                    if len(parts) < 6:
                        continue
                
                try:
                    # 提取并转换原始数据
                    raw_accel = np.array([float(parts[0]), float(parts[1]), float(parts[2])])
                    raw_gyro = np.array([float(parts[3]), float(parts[4]), float(parts[5])])
                    
                    # 自定义校准参数
                    accel_offset = np.array([-100.0, -260.0, 0.0])
                    gyro_offset = np.array([0.0, -50.0, 10.0])
                    
                    # 转换为物理量并应用校准
                    accel = convert_lsb_to_si(raw_accel, is_accel=True, calib_offset=accel_offset)
                    gyro = convert_lsb_to_si(raw_gyro, is_accel=False, calib_offset=gyro_offset)
                    
                    # 添加到数据列表
                    accel_data.append(accel)
                    gyro_data.append(gyro)
                    
                    # 更新姿态估计
                    estimator.update(gyro, accel)
                    roll, pitch, yaw = estimator.get_attitude(degrees=True)
                    # roll, pitch, yaw = estimator.get_euler_angles()
                    
                    # 记录角度
                    pitch_angles.append(pitch)
                    roll_angles.append(roll)
                    yaw_angles.append(yaw)
                    
                    extracted_count += 1
                    
                    # 进度报告
                    if extracted_count % 500 == 0:
                        elapsed = time.time() - start_time
                        print(f"已处理 {extracted_count} 条数据, 用时: {elapsed:.2f}秒")
                        
                except (ValueError, IndexError) as e:
                    print(f"警告: 第 {line_count} 行数据格式错误: '{line.strip()}' -> {e}")
                    continue
            
            elapsed = time.time() - start_time
            print(f"处理完成: 总行数={line_count}, 有效IMU数据行={extracted_count}, 用时: {elapsed:.2f}秒")
            
            return pitch_angles, roll_angles, yaw_angles, np.array(accel_data), np.array(gyro_data)
    
    except Exception as e:
        traceback.print_exc()
        print(f"处理过程中出错: {str(e)}")
        return [], [], [], [], []

def plot_attitude_data(pitches, rolls, yaws):
    """绘制三轴姿态角度图"""
    plt.figure(figsize=(14, 12))
    
    # 俯仰角
    plt.subplot(3, 1, 1)
    plt.plot(pitches, 'g-', label='Pitch', linewidth=1.5)
    plt.title('Pitch Angle')
    plt.ylabel('Degrees')
    plt.grid(True, linestyle='--', alpha=0.7)
    plt.legend()
    plt.ylim([-180, 180])
    
    # 横滚角
    plt.subplot(3, 1, 2)
    plt.plot(rolls, 'r-', label='Roll', linewidth=1.5)
    plt.title('Roll Angle')
    plt.ylabel('Degrees')
    plt.grid(True, linestyle='--', alpha=0.7)
    plt.legend()
    plt.ylim([-180, 180])
    
    # 航向角
    plt.subplot(3, 1, 3)
    plt.plot(yaws, 'b-', label='Yaw', linewidth=1.5)
    plt.title('Yaw Angle')
    plt.xlabel('Samples')
    plt.ylabel('Degrees')
    plt.grid(True, linestyle='--', alpha=0.7)
    plt.legend()
    plt.ylim([-180, 180])
    
    plt.tight_layout()
    
    # 保存图像到文件
    timestamp = time.strftime("%Y%m%d-%H%M%S")
    output_path = f"image/attitude_plot_{timestamp}.png"
    plt.savefig(output_path, dpi=300)
    print(f"姿态图已保存到: {output_path}")
    
    plt.show()

def plot_sensor_data(accels, gyros):
    """绘制传感器原始数据图"""
    plt.figure(figsize=(14, 8))
    
    # 加速度计数据
    plt.subplot(2, 1, 1)
    plt.plot(accels[:, 0], 'r-', label='Accel X', alpha=0.7)
    plt.plot(accels[:, 1], 'g-', label='Accel Y', alpha=0.7)
    plt.plot(accels[:, 2], 'b-', label='Accel Z', alpha=0.7)
    plt.title('Accelerometer Data')
    plt.ylabel('g')
    plt.grid(True, linestyle='--', alpha=0.5)
    plt.legend()
    
    # 陀螺仪数据
    plt.subplot(2, 1, 2)
    plt.plot(gyros[:, 0], 'r-', label='Gyro X', alpha=0.7)
    plt.plot(gyros[:, 1], 'g-', label='Gyro Y', alpha=0.7)
    plt.plot(gyros[:, 2], 'b-', label='Gyro Z', alpha=0.7)
    plt.title('Gyroscope Data')
    plt.xlabel('Samples')
    plt.ylabel('rad/s')
    plt.grid(True, linestyle='--', alpha=0.5)
    plt.legend()
    
    plt.tight_layout()
    plt.show()

def main():
    input_file = Path("E:/Code/InertialNavigation/IMUAttitude/data/pitch_roll_to_90.txt")
    
    # 处理数据文件并获取姿态数据
    pitches, rolls, yaws, accels, gyros = process_imu_data(input_file)
    
    if pitches:
        print(f"\n处理结果统计:")
        print(f"样本数量: {len(pitches)}")
        print(f"起始角度: Pitch={pitches[0]:.2f}°, Roll={rolls[0]:.2f}°, Yaw={yaws[0]:.2f}°")
        print(f"结束角度: Pitch={pitches[-1]:.2f}°, Roll={rolls[-1]:.2f}°, Yaw={yaws[-1]:.2f}°")
        print(f"俯仰角范围: {np.min(pitches):.2f}° 到 {np.max(pitches):.2f}°")
        print(f"横滚角范围: {np.min(rolls):.2f}° 到 {np.max(rolls):.2f}°")
        print(f"航向角范围: {np.min(yaws):.2f}° 到 {np.max(yaws):.2f}°")
        
        # 绘制姿态数据
        # plot_attitude_data(pitches, rolls, yaws)
        
        # 绘制传感器原始数据
        plot_sensor_data(accels, gyros)
        
    else:
        print("未提取到有效数据")

if __name__ == "__main__":
    main()