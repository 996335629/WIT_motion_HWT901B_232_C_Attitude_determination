# Instruction

The folder name is platform or language. Please find the corresponding folder according to your platform and programming language before using it

## C++_SDK Quick Start

https://support-73.gitbook.io/witmotion-sdk/wit-standard-protocol/sdk/c++_sdk-quick-start

# 使用说明

文件夹名称为平台或者变成语言，使用前请按照您的所属平台和和所用编程语言来找对对应的文件夹

## 说明文档

https://wit-motion.yuque.com/wumwnr/ltst03/gnh640?singleDoc# 《C++_SDK快速上手》

## 使用方法
1.WIT_motion_HWT901B_232的6轴/9轴IMU解算
2.先在sensor_interface.cpp里选择串口号和波特率，可以先使用WIT_motion的上位机自动搜素一下并使用传感器。
3.在主程序里选择filetr_type 变更滤波器算法。

# 相关原理

1. 坐标系定义
   
导航坐标系 (n系)：东北天 (ENU)
X轴 → 东 (E)
Y轴 → 北 (N)
Z轴 → 天 (U)

载体坐标系 (b系)：右前上
X轴 → 右
Y轴 → 前
Z轴 → 上

旋转顺序：ZYX内旋（先绕Z轴转偏航角yaw ψ，再绕新Y轴转俯仰角pitch θ，最后绕新X轴转横滚角roll φ）

四元数: q_0=w, q_1=x, q_2=y, q_3=z (Hamilton)

Rbn=Rz(ψ)Ry(θ)Rx(ϕ)

roll=atan2(ay,az);

pitch=atan2(-ax,sqrt(ay^2+az^2))

hx=mbx*cos(pitch) + mbz*cos(roll)*sin(pitch) + mby*sin(pitch)*sin(roll)

hy=mby*cos(roll) - mbz*sin(roll)

yaw=atan2(-hy,hx)
# MATLAB推导
syms pitch roll yaw H V real
% 定义基本旋转矩阵（坐标变换形式）

Rx = @(a) [1 0 0; 0 cos(a) sin(a); 0 -sin(a) cos(a)];

Ry = @(a) [cos(a) 0 -sin(a); 0 1 0; sin(a) 0 cos(a)];

Rz = @(a) [cos(a) sin(a) 0; -sin(a) cos(a) 0; 0 0 1];

% 从导航系到机体系
C_n2B = Rx(roll) * Ry(pitch) * Rz(yaw);

syms mx my mz g H V

g_n =[0 0 g].';

g_b=C_n2B*g_n;

g_b=simplify(g_b)%这个是对的

R_horiz = Ry(-1*pitch) * Rx(-1*roll);

syms mbx mby mbz

m_b=[mbx mby mbz].'

m_h = simplify(R_horiz * m_b)
 
 
