import pandas as pd
import matplotlib.pyplot as plt

# 加载CSV文件
data = pd.read_csv('attitude_output.csv')

# 创建图形
plt.figure(figsize=(10, 6))

# 绘制三条曲线
plt.plot(data['Roll(deg)'], label='Roll (deg)', color='blue')
plt.plot(data['Pitch(deg)'], label='Pitch (deg)', color='red')
plt.plot(data['Yaw(deg)'], label='Yaw (deg)', color='green')

# 添加图例和标签
plt.title('Attitude Angles Variation')
plt.xlabel('Sample Index')
plt.ylabel('Angle (degrees)')
plt.legend()

# 显示网格
plt.grid(True)

# 显示图形
plt.show()