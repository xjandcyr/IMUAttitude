import re
import sys
import os
from datetime import datetime
from pathlib import Path

def detect_file_encoding(file_path):
    """
    检测并返回文件的正确编码
    """
    encodings = ['utf-8', 'utf-16', 'utf-8-sig', 'latin1', 'iso-8859-1']
    
    for encoding in encodings:
        try:
            with open(file_path, 'r', encoding=encoding) as f:
                # 尝试读取少量数据验证编码
                f.read(1024)
            return encoding
        except UnicodeDecodeError:
            continue
        except Exception:
            continue
    
    # 如果所有编码都失败，尝试最后两种方法
    try:
        with open(file_path, 'rb') as f:
            return f.readline().decode('utf-8-sig').splitlines()[0]
        return 'utf-8-sig'
    except:
        return 'utf-8'  # 作为最后的备选方案

def extract_imu_data(input_path, output_path):
    """
    从日志文件提取IMU数据并保存为CSV
    
    参数:
        input_path: 输入日志文件路径
        output_path: 输出CSV文件路径
    """
    # 验证文件存在性
    input_path = Path(input_path)
    output_path = Path(output_path)
    if not input_path.is_file():
        print(f"错误: 文件不存在 - {input_path}")
        return
    
    # 数据提取计数器
    total_lines = 0
    extracted_lines = 0
    
    # 创建输出目录（如果需要）
    output_path.parent.mkdir(parents=True, exist_ok=True)
    
    # 检测文件编码
    detected_encoding = detect_file_encoding(input_path)
    print(f"检测到文件编码: {detected_encoding}")
    
    # 用于匹配IMU数据的正则表达式
    imu_pattern = re.compile(
        r'imu data:\s*([-+]?\d+)\s+([-+]?\d+)\s+([-+]?\d+)\s*([-+]?\d+)\s+([-+]?\d+)\s+([-+]?\d+)'
    )

    # imu_pattern = re.compile(
    #     r'imu data :\s*([-+]?\d+)\s+([-+]?\d+)\s+([-+]?\d+)\s*,\s*([-+]?\d+)\s+([-+]?\d+)\s+([-+]?\d+)'
    # )
    
    start_time = datetime.now()
    
    try:
        with open(input_path, 'r', encoding=detected_encoding) as infile, open(output_path, 'w', encoding='utf-8') as outfile:
            # 写入CSV文件头
            # outfile.write("accel_x,accel_y,accel_z,gyro_x,gyro_y,gyro_z\n")
            
            print(f"开始处理文件: {input_path}")
            print(f"检测编码: {detected_encoding}")
            
            for line in infile:
                total_lines += 1
                match = imu_pattern.search(line)
                
                if match:
                    # 提取6个数值
                    data = [
                        match.group(1),  # accel_x
                        match.group(2),  # accel_y
                        match.group(3),  # accel_z
                        match.group(4),  # gyro_x
                        match.group(5),  # gyro_y
                        match.group(6)   # gyro_z
                    ]
                    
                    # 写入CSV行
                    outfile.write('    '.join(data) + '\n')
                    extracted_lines += 1
            
            # 处理完成后的统计
            processing_time = datetime.now() - start_time
            
            print("complete!")
            print(f"total_lines: {total_lines}")
            print(f"extracted_lines: {extracted_lines}")
            print(f"processing_time: {processing_time.total_seconds():.2f}秒")
            print(f"output_path: {output_path}")
    
    except Exception as e:
        print(f"处理过程中出错: {str(e)}")
        import traceback
        traceback.print_exc()

if __name__ == "__main__":
    # 默认文件路径设置
    path_string = "E:/Code/InertialNavigation/IMUAttitude/data/static_angle"
    # path_string = "C:/Users/17302/Desktop/A10开风机对姿态角的影响/10号机SN0090/风机地毯增压"
    input_file = Path(path_string + "/imu_attitude.log")     # 默认输入文件名
    output_file = Path(path_string + "/imu_attitude.txt")   # 默认输出文件名
    
    # 如果有命令行参数则使用自定义路径
    if len(sys.argv) > 1:
        input_file = Path(sys.argv[1])
    
    if len(sys.argv) > 2:
        output_file = Path(sys.argv[2])
    
    # 执行提取
    extract_imu_data(input_file, output_file)
