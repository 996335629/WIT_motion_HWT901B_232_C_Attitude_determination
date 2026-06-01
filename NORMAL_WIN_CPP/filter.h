#ifndef MAHONY_FILTER_H
#define MAHONY_FILTER_H

// 初始化滤波器
void Mahony_Init(void);

// 6轴更新（陀螺仪 deg/s，加速度计 g，时间间隔 dt 秒）
void Mahony_Update_6dof(float gx, float gy, float gz,
    float ax, float ay, float az,
    float dt);

// 获取当前四元数（w, x, y, z）
void Mahony_GetQuaternion(float* q0, float* q1, float* q2, float* q3);

// 可选：调整参数
void Mahony_SetGains(float kp, float ki);

#endif#pragma once
