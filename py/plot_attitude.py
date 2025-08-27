import pandas as pd
import matplotlib.pyplot as plt

# 加载CSV文件
data = pd.read_csv('attitude_output.csv')

# 创建图形
plt.figure(figsize=(10, 6))

# 绘制三条角度曲线
# plt.plot(data['Roll(deg)'], label='Roll (deg)', color='blue')
# plt.plot(data['Pitch(deg)'], label='Pitch (deg)', color='red')
# plt.plot(data['Yaw(deg)'], label='Yaw (deg)', color='green')

# 绘制四元数曲线
# plt.plot(data['q0'], label='q0', color='purple')
# plt.plot(data['q1'], label='q1', color='orange')
# plt.plot(data['q2'], label='q2', color='cyan')
# plt.plot(data['q3'], label='q3', color='magenta')

# 绘制旋转矩阵曲线
# plt.plot(data['R11'], label='R11', color='green')
# plt.plot(data['R21'], label='R21', color='orange')
# plt.plot(data['R31'], label='R31', color='cyan')
# plt.plot(data['R32'], label='R32', color='magenta')
# plt.plot(data['R33'], label='R33', color='red')

# 绘制四元数速度曲线
# plt.plot(data['qDot_w'], label='qDot_w', color='purple')
# plt.plot(data['qDot_x'], label='qDot_x', color='orange')
# plt.plot(data['qDot_y'], label='qDot_y', color='cyan')
plt.plot(data['qDot_z'], label='qDot_z', color='magenta')


# 添加图例和标签
plt.title('Attitude Angles Variation')
plt.xlabel('Sample Index')
plt.ylabel('Angle (degrees)')
plt.legend()

# 显示网格
plt.grid(True)

# 显示图形
plt.show()