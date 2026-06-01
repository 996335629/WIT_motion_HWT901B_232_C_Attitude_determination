#include "string.h"
#include "Math.h"
#include "windows.h"
#include "Com.h"
#include <stdio.h>
#include <conio.h>
#include <math.h>
#include "wit_c_sdk.h"
#include "sensor_interface.h"

/*======================================================================
 *  Madgwick AHRS 6轴算法 (无磁力计) + 角度初始化
 *
 *  导航系:  东北天 (ENU)      X=East, Y=North, Z=Up
 *  机体系:  右前上 (RFU)      X=Right, Y=Forward, Z=Up
 *  旋转:    ZYX 内旋          yaw(绕Z) → pitch(绕Y) → roll(绕X)
 *  四元数:  quat0=w, quat1=x, quat2=y, quat3=z
 *  欧拉角:  roll=绕X, pitch=绕Y, yaw=绕Z
 *
 *  注意: 6轴无磁力计时, yaw会随时间漂移
 *======================================================================*/

#define DEG_TO_RAD  0.017453292519943295769236907684886f
#define RAD_TO_DEG  57.295779513082320876798154814105f
#define M_PI        3.14159265358979323846

 /*---------- Madgwick 可调参数 ----------*/
 /*  beta: 梯度下降步长
  *  越大 → 越信任加速度计 (收敛快, 抗振动差)
  *  越小 → 越信任陀螺仪   (输出平滑, 收敛慢)
  *  典型值: 0.01 ~ 0.5                             */
#define BETA            0.05f

  /*---------- 万向锁衰减参数 ----------*/
  /*  sin(70°)=0.940  sin(80°)=0.985  sin(85°)=0.996 */
#define GL_SIN_START    0.940f   /* ~70° 开始衰减 */
#define GL_SIN_END      0.996f   /* ~85° 完全关闭 */

/*---------- 初始化采样参数 ----------*/
#define INIT_SAMPLES    100
#define INIT_DELAY_MS   10

/*---------- 四元数状态 ----------*/
static float quat0 = 1.0f, quat1 = 0.0f, quat2 = 0.0f, quat3 = 0.0f;

/*---------- 快速开方倒数 (Quake III) ----------*/
static float inv_sqrt(float x)
{
    float half = 0.5f * x;
    long  i = *(long*)&x;
    i = 0x5f3759df - (i >> 1);
    x = *(float*)&i;
    x = x * (1.5f - half * x * x);
    return x;
}

/*======================================================================
 *  角度初始化: 从加速度计推算初始 roll / pitch, 转四元数
 *
 *  静止时加速度计测量 (ENU + RFU, Z轴朝上时 a = [0, 0, +1] g):
 *
 *    由 R_n2b·[0,0,1] 展开得:
 *      ax = -sin(pitch)
 *      ay =  sin(roll) · cos(pitch)
 *      az =  cos(roll) · cos(pitch)
 *
 *  反解:
 *      roll  = atan2(ay, az)
 *      pitch = atan2(-ax, √(ay² + az²))
 *      yaw   = 0  (6轴无法确定航向)
 *
 *  四元数:  ZYX内旋, yaw=0 →  q = qy(pitch) ⊗ qx(roll)
 *======================================================================*/
static void QuaternionInitFromAccel(float ax, float ay, float az)
{
    float roll = atan2f(ay, az);
    float pitch = atan2f(-ax, sqrtf(ay * ay + az * az));

    float cp = cosf(pitch * 0.5f);
    float sp = sinf(pitch * 0.5f);
    float cr = cosf(roll * 0.5f);
    float sr = sinf(roll * 0.5f);

    /*  q = qy(θ) ⊗ qx(φ),  θ=pitch, φ=roll
     *    q0 =  cos(θ/2)·cos(φ/2)
     *    q1 =  cos(θ/2)·sin(φ/2)
     *    q2 =  sin(θ/2)·cos(φ/2)
     *    q3 = -sin(θ/2)·sin(φ/2)                    */
    quat0 = cp * cr;
    quat1 = cp * sr;
    quat2 = sp * cr;
    quat3 = -sp * sr;
}

/*======================================================================
 *  Madgwick 6轴更新
 *
 *  输入: gx,gy,gz [deg/s],  ax,ay,az [g],  dt [s]
 *
 *  原理:
 *    1) 陀螺仪积分:    q_dot_ω = 0.5 · q ⊗ ω
 *    2) 梯度下降修正:  目标函数 f(q) = v(q) − a_measured
 *       梯度 ∇f = J^T · f,  归一化后得修正方向 s
 *    3) 合成:           q_dot = q_dot_ω − β · s
 *    4) 积分 + 归一化:  q = q + q_dot · dt
 *
 *  与 Mahony 的区别:
 *    Mahony  用 PI 反馈修正陀螺仪, 然后积分
 *    Madgwick 用梯度下降直接修正四元数微分
 *======================================================================*/
static void MadgwickAHRSupdate6DOF(float gx, float gy, float gz,
    float ax, float ay, float az,
    float dt)
{
    float recipNorm;
    float s0, s1, s2, s3;
    float qDot1, qDot2, qDot3, qDot4;
    float _2q0, _2q1, _2q2, _2q3;
    float _4q0, _4q1, _4q2;
    float _8q1, _8q2;
    float q0q0, q1q1, q2q2, q3q3;

    /* 陀螺仪 deg/s → rad/s */
    gx *= DEG_TO_RAD;
    gy *= DEG_TO_RAD;
    gz *= DEG_TO_RAD;

    /*------ Step 1: 四元数微分 (纯陀螺仪) ------*/
    qDot1 = 0.5f * (-quat1 * gx - quat2 * gy - quat3 * gz);
    qDot2 = 0.5f * (quat0 * gx + quat2 * gz - quat3 * gy);
    qDot3 = 0.5f * (quat0 * gy - quat1 * gz + quat3 * gx);
    qDot4 = 0.5f * (quat0 * gz + quat1 * gy - quat2 * gx);

    /*------ Step 2~3: 加速度计梯度下降修正 ------*/
    if (!((ax == 0.0f) && (ay == 0.0f) && (az == 0.0f)))
    {
        /* 归一化加速度计 */
        recipNorm = inv_sqrt(ax * ax + ay * ay + az * az);
        ax *= recipNorm;
        ay *= recipNorm;
        az *= recipNorm;

        /* 预计算辅助变量 */
        _2q0 = 2.0f * quat0;  _2q1 = 2.0f * quat1;
        _2q2 = 2.0f * quat2;  _2q3 = 2.0f * quat3;
        _4q0 = 4.0f * quat0;  _4q1 = 4.0f * quat1;
        _4q2 = 4.0f * quat2;
        _8q1 = 8.0f * quat1;  _8q2 = 8.0f * quat2;
        q0q0 = quat0 * quat0; q1q1 = quat1 * quat1;
        q2q2 = quat2 * quat2; q3q3 = quat3 * quat3;

        /* 梯度下降修正步: ∇f = J_g^T · f_g
         *
         *  J_g = [[−2q2,  2q3, −2q0,  2q1],
         *         [ 2q1,  2q0,  2q3,  2q2],
         *         [   0, −4q1, −4q2,    0]]
         *
         *  f_g = [ 2(q1q3−q0q2) − ax ]
         *        [ 2(q0q1+q2q3) − ay ]
         *        [ q0²−q1²−q2²+q3² − az ]           */
        s0 = _4q0 * q2q2 + _2q2 * ax + _4q0 * q1q1 - _2q1 * ay;
        s1 = _4q1 * q3q3 - _2q3 * ax + 4.0f * q0q0 * quat1
            - _2q0 * ay - _4q1 + _8q1 * q1q1 + _8q1 * q2q2 + _4q1 * az;
        s2 = 4.0f * q0q0 * quat2 + _2q0 * ax + _4q2 * q3q3
            - _2q3 * ay - _4q2 + _8q2 * q1q1 + _8q2 * q2q2 + _4q2 * az;
        s3 = 4.0f * q1q1 * quat3 - _2q1 * ax
            + 4.0f * q2q2 * quat3 - _2q2 * ay;

        /* 归一化梯度 (方向保留, 幅度归一) */
        recipNorm = inv_sqrt(s0 * s0 + s1 * s1 + s2 * s2 + s3 * s3);
        s0 *= recipNorm;
        s1 *= recipNorm;
        s2 *= recipNorm;
        s3 *= recipNorm;

        /* 万向锁衰减: pitch→±90° 时逐步关闭修正
         *  (归一化之后再乘权重, 否则归一化会抵消缩放)  */
        {
            float sin_p = 2.0f * (quat0 * quat2 - quat1 * quat3);
            float abs_sp = fabsf(sin_p);
            if (abs_sp > GL_SIN_START)
            {
                float w = (GL_SIN_END - abs_sp)
                    / (GL_SIN_END - GL_SIN_START);
                if (w < 0.0f) w = 0.0f;
                if (w > 1.0f) w = 1.0f;
                s0 *= w;
                s1 *= w;
                s2 *= w;
                s3 *= w;
            }
        }

        /* 施加梯度下降反馈:  q_dot = q_dot_ω − β·s */
        qDot1 -= BETA * s0;
        qDot2 -= BETA * s1;
        qDot3 -= BETA * s2;
        qDot4 -= BETA * s3;
    }

    /*------ Step 4: 积分 + 归一化 ------*/
    quat0 += qDot1 * dt;
    quat1 += qDot2 * dt;
    quat2 += qDot3 * dt;
    quat3 += qDot4 * dt;

    recipNorm = inv_sqrt(quat0 * quat0 + quat1 * quat1
        + quat2 * quat2 + quat3 * quat3);
    quat0 *= recipNorm;
    quat1 *= recipNorm;
    quat2 *= recipNorm;
    quat3 *= recipNorm;
}

/*======================================================================
 *  四元数 → 欧拉角  (ZYX 内旋分解)
 *
 *  R = Rz(ψ)·Ry(θ)·Rx(φ),  对应矩阵元素:
 *    roll  (φ, 绕X) = atan2( 2(q0q1 + q2q3),  q0²−q1²−q2²+q3² )
 *    pitch (θ, 绕Y) = asin ( 2(q0q2 − q1q3) )
 *    yaw   (ψ, 绕Z) = atan2( 2(q0q3 + q1q2),  q0²+q1²−q2²−q3² )
 *======================================================================*/
static void QuaternionToEuler(float* roll, float* pitch, float* yaw)
{
    float sinp = 2.0f * (quat0 * quat2 - quat1 * quat3);
    if (sinp > 1.0f) sinp = 1.0f;
    if (sinp < -1.0f) sinp = -1.0f;

    *roll = atan2f(2.0f * (quat0 * quat1 + quat2 * quat3),
        quat0 * quat0 - quat1 * quat1
        - quat2 * quat2 + quat3 * quat3);

    *pitch = asinf(sinp);

    *yaw = atan2f(2.0f * (quat0 * quat3 + quat1 * quat2),
        quat0 * quat0 + quat1 * quat1
        - quat2 * quat2 - quat3 * quat3);
}

/*======================================================================*/

void main(void)
{
    float accel[3], gyro[3], Angle[3], h[3];
    float roll, pitch, yaw;
    DWORD prevTime, currTime;
    float dt;
    int   printCnt = 0;

    OpenCOMDevice(iComPort, iBaud);
    WitInit(WIT_PROTOCOL_NORMAL, 0x50);
    WitSerialWriteRegister(SensorUartSend);
    WitRegisterCallBack(CopeSensorData);
    AutoScanSensor();

    /*======================================================
     *  角度初始化: 采集加速度计均值, 推算初始 roll / pitch
     *  (必须在主循环前完成, 让初始四元数尽快收敛到真实姿态)
     *======================================================*/
    {
        float ax_sum = 0.0f, ay_sum = 0.0f, az_sum = 0.0f;
        int   cnt = 0;
        float init_roll, init_pitch, init_yaw;

        printf("Initializing orientation from accelerometer...\r\n");

        for (int i = 0; i < INIT_SAMPLES; i++)
        {
            Sleep(INIT_DELAY_MS);

            float a[3];
            a[0] = (float)sReg[AX] / 32768.0f * 16.0f;
            a[1] = (float)sReg[AX + 1] / 32768.0f * 16.0f;
            a[2] = (float)sReg[AX + 2] / 32768.0f * 16.0f;

            /* 只取幅值合理的样本 (1g ± 50%) */
            float norm = sqrtf(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
            if (norm > 0.5f && norm < 2.0f)
            {
                ax_sum += a[0];
                ay_sum += a[1];
                az_sum += a[2];
                cnt++;
            }
        }

        if (cnt > 10)
        {
            ax_sum /= cnt;
            ay_sum /= cnt;
            az_sum /= cnt;

            QuaternionInitFromAccel(ax_sum, ay_sum, az_sum);
            QuaternionToEuler(&init_roll, &init_pitch, &init_yaw);

            printf("  Accel avg:    [%7.3f, %7.3f, %7.3f] g  (%d samples)\r\n",
                ax_sum, ay_sum, az_sum, cnt);
            printf("  Init Euler:   roll = %7.2f  pitch = %7.2f  yaw = %7.2f (deg)\r\n",
                init_roll * RAD_TO_DEG, init_pitch * RAD_TO_DEG, init_yaw * RAD_TO_DEG);
            printf("  Init Quat:    [%.4f, %.4f, %.4f, %.4f]\r\n\r\n",
                quat0, quat1, quat2, quat3);
        }
        else
        {
            printf("  Warning: only %d valid samples, using default q=[1,0,0,0]\r\n\r\n", cnt);
        }
    }

    prevTime = GetTickCount();

    while (1)
    {
        Sleep(10);

        /* 计算实际 dt */
        currTime = GetTickCount();
        dt = (float)(currTime - prevTime) / 1000.0f;
        prevTime = currTime;
        if (dt <= 0.0f || dt > 0.5f) dt = 0.01f;

        /* 读取传感器原始数据 */
        for (int i = 0; i < 3; i++)
        {
            accel[i] = (float)sReg[AX + i] / 32768.0f * 16.0f;
            gyro[i] = (float)sReg[GX + i] / 32768.0f * 2000.0f;
            Angle[i] = (float)sReg[Roll + i] / 32768.0f * 180.0f;
            h[i] = (float)sReg[HX + i] / 32768.0f * 400.0f;
        }

        /* Madgwick 6轴姿态更新 */
        MadgwickAHRSupdate6DOF(gyro[0], gyro[1], gyro[2],
            accel[0], accel[1], accel[2], dt);

        /* 四元数 → 欧拉角 */
        QuaternionToEuler(&roll, &pitch, &yaw);

        /* 限速打印 (~10Hz) */
        if (++printCnt >= 10)
        {
            printCnt = 0;
            printf("a:   %8.3f %8.3f %8.3f  (g)\r\n",
                accel[0], accel[1], accel[2]);
            printf("w:   %8.3f %8.3f %8.3f  (deg/s)\r\n",
                gyro[0], gyro[1], gyro[2]);
            printf("Angle(True value): roll=%8.3f  pitch=%8.3f  yaw=%8.3f  (deg)\r\n",
                Angle[0], Angle[1], Angle[2]);
            printf("Euler(Madgwick):   roll=%8.3f  pitch=%8.3f  yaw=%8.3f  (deg)\r\n\r\n",
                roll * RAD_TO_DEG, pitch * RAD_TO_DEG, yaw * RAD_TO_DEG);
        }
    }
}
