#include "string.h"
#include "Math.h"
#include "windows.h"
#include "Com.h"
#include <stdio.h>
#include <conio.h>
#include <math.h>

//imu串口数据接收库 将主程序原来包含的用来接收角速度，加速度计，磁力计的数据的函数移动到sensor_interface里了
#include "sensor_interface.h"

//矩阵运算库 移植时需要换 stm32用ARM CMSIS-DSP软件库 ESP32用BasicLinearAlgebra (BLA)之类的
#include <Eigen/Dense>
#include <Eigen/Geometry>
using namespace Eigen;
/*======================================================================
 *  Witmotion 9轴算法 (加速度计 + 陀螺仪 + 磁力计)
 *
 *  导航系:  东北天 (ENU)      X=East, Y=North, Z=Up
 *  机体系:  右前上 (RFU)      X=Right, Y=Forward, Z=Up
 *  旋转:    ZYX 内旋          yaw(绕Z) → pitch(绕Y) → roll(绕X)
 *  四元数:  q_0=w, q_1=x, q_2=y, q_3=z
 *  欧拉角:  roll=绕X, pitch=绕Y, yaw=绕Z
 *======================================================================*/

//角度的转换 
#define DEG_TO_RAD  0.017453292519943295769236907684886f
#define RAD_TO_DEG  57.295779513082320876798154814105f
#define M_PI        3.14159265358979323846


/*---------- 初始化采样 ----------*/
#define INIT_SAMPLES  100
#define INIT_DELAY_MS 10

/*---------- 超时检测 ----------*/
#define DATA_TIMEOUT_MS  300   // 超时时间ms
ULONGLONG g_lastDataTime = 0;

/* ====== 滤波器截止频率 (可调) ====== */
#define LPF_ACCEL_FC    5.0f      // 加速度计低通截止频率 Hz (5~20)
#define LPF_MAG_FC      5.0f       // 磁力计低通截止频率 Hz   (2~10)
#define HPF_GYRO_FC     0.1f       // 陀螺仪高通截止频率 Hz   (0.05~0.5)

/* ====== 滤波器状态变量 ====== */
static float lp_accel[3] = { 0 }, lp_accel_init = 0;
static float lp_mag[3] = { 0 }, lp_mag_init = 0;
static float hp_gyro[3] = { 0 }, hp_gyro_init = 0;
static float gyro_prev[3] = { 0 };

/*---------- 四元数状态 ----------*/
static float q_0 = 1.0f, q_1 = 0.0f, q_2 = 0.0f, q_3 = 0.0f;

/*---------- 积分误差反馈 ----------*/
static float ix = 0.0f, iy = 0.0f, iz = 0.0f;

/*---------- 磁力计硬铁校正偏移(默认0, 根据实际标定设置) ----------*/
static float mag_offset[3] = { 0.0f, 0.0f, 0.0f };

/*---------- 快速开方倒数 ----------*/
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
 *  角度初始化: 加速度计 → roll/pitch, 磁力计 → yaw → 四元数
 *
 *  重力在机体系的投影(由 R_n2b·[0,0,1] 展开):
 *    ax = -sin(pitch)
 *    ay =  sin(roll)·cos(pitch)
 *    az =  cos(roll)·cos(pitch)
 *
 *  倾斜补偿磁力计:
 *    m_level = Ry(pitch) · Rx(roll) · m_body
 *    m_level_x = mx·cosθ + my·sinφ·sinθ + mz·cosφ·sinθ
 *    m_level_y = my·cosφ − mz·sinφ
 *
 *  yaw = atan2(−m_level_x, m_level_y)
 *    设备朝北: m_level_x≈0, m_level_y>0 → yaw≈0   ✓
 *    设备朝东: m_level_x<0, m_level_y≈0 → yaw≈π/2  ✓
 *
 *  四元数 = qz(yaw) ⊗ qy(pitch) ⊗ qx(roll)
 *======================================================================*/
static void QuaternionInitFromAccelMag(float ax, float ay, float az,
    float mx, float my, float mz, float* q_0, float* q_1, float* q_2, float* q_3)
{
    float roll, pitch, yaw;
    float mxh, myh;
    float cp, sp, cr, sr, cy, sy;

    /*--- 加速度计算初始角度 ---*/
    roll = atan2f(ay, az);
    pitch = atan2f(-ax, sqrtf(ay * ay + az * az));

    /*--- 倾斜补偿航向 ---*/
    mxh = mx * cosf(pitch) + my * sinf(roll) * sinf(pitch)
        + mz * cosf(roll) * sinf(pitch);
    myh = my * cosf(roll) - mz * sinf(roll);
    yaw = atan2f(mxh, myh);

    /*--- 欧拉角转换 ---*/
    cy = cosf(yaw * 0.5f);  sy = sinf(yaw * 0.5f);
    cp = cosf(pitch * 0.5f);  sp = sinf(pitch * 0.5f);
    cr = cosf(roll * 0.5f);  sr = sinf(roll * 0.5f);

    *q_0 = cy * cp * cr + sy * sp * sr;
    *q_1 = cy * cp * sr - sy * sp * cr;
    *q_2 = cy * sp * cr + sy * cp * sr;
    *q_3 = sy * cp * cr - cy * sp * sr;
}

/*======================================================================
 *  Mahony 9轴更新
 *
 *  输入: gx,gy,gz [deg/s], ax,ay,az [g], mx,my,mz [任意单位], dt [s]
 *
 *  加速度计修正 (与6轴相同):
 *    v  = R_n2b·[0,0,1]  (估计重力在机体系的方向)
 *    e_a = a_measured × v
 *    万向锁区域衰减 e_a
 *
 *  磁力计修正 (9轴新增):
 *    h  = R_b2n·m          (磁力计旋转到导航系)
 *    bN = √(hx²+hy²)      (水平分量幅度)
 *    w  = R_n2b·[0,bN,hz]  (参考方向旋转回机体系)
 *    e_m = m × w           (误差)
 *
 *  合并PI:
 *    gx += Kp·e_a + KpMag·e_m + Ki·∫(e_a+e_m)dt
 *======================================================================*/
void MahonyAHRSupdate9DOF(
    float gx, float gy, float gz,          // 陀螺仪（度/秒）
    float ax, float ay, float az,          // 加速度计（g）
    float mx, float my, float mz,          // 磁力计（高斯）
    float dt,                              
    float Kp, float Ki, float KpMag,       // 控制增益
    float* ix, float* iy, float* iz,       // 积分误差项（输入/输出）
    float* q_0, float* q_1, float* q_2, float* q_3)  // 四元数（输入/输出）
{
    float norm;
    float vx, vy, vz;
    float ex_a = 0, ey_a = 0, ez_a = 0;
    float ex_m = 0, ey_m = 0, ez_m = 0;
    float q_0q_0, q_0q_1, q_0q_2, q_0q_3;
    float q_1q_1, q_1q_2, q_1q_3, q_2q_2, q_2q_3, q_3q_3;

    // 角度转弧度（若输入已是弧度可跳过）
    gx *= DEG_TO_RAD;
    gy *= DEG_TO_RAD;
    gz *= DEG_TO_RAD;

    /* ======= 加速度计修正 ======= */
    if (!((ax == 0.0f) && (ay == 0.0f) && (az == 0.0f))) {
        norm = inv_sqrt(ax * ax + ay * ay + az * az);
        ax *= norm;  ay *= norm;  az *= norm;

        vx = 2.0f * (*q_1 * *q_3 - *q_0 * *q_2);
        vy = 2.0f * (*q_0 * *q_1 + *q_2 * *q_3);
        vz = *q_0 * *q_0 - *q_1 * *q_1
            - *q_2 * *q_2 + *q_3 * *q_3;

        ex_a = ay * vz - az * vy;
        ey_a = az * vx - ax * vz;
        ez_a = ax * vy - ay * vx;
    }

    /* ======= 磁力计修正 ======= */
    if (!((mx == 0.0f) && (my == 0.0f) && (mz == 0.0f))) {
        norm = inv_sqrt(mx * mx + my * my + mz * mz);
        mx *= norm;  my *= norm;  mz *= norm;

        q_0q_0 = *q_0 * *q_0;  q_0q_1 = *q_0 * *q_1;
        q_0q_2 = *q_0 * *q_2;  q_0q_3 = *q_0 * *q_3;
        q_1q_1 = *q_1 * *q_1;  q_1q_2 = *q_1 * *q_2;
        q_1q_3 = *q_1 * *q_3;  q_2q_2 = *q_2 * *q_2;
        q_2q_3 = *q_2 * *q_3;  q_3q_3 = *q_3 * *q_3;

        // h = R_b2n·m 变化矩阵-四元数
        float hx = (q_0q_0 + q_1q_1 - q_2q_2 - q_3q_3) * mx
            + 2.0f * (q_1q_2 - q_0q_3) * my
            + 2.0f * (q_1q_3 + q_0q_2) * mz;
        float hy = 2.0f * (q_1q_2 + q_0q_3) * mx
            + (q_0q_0 - q_1q_1 + q_2q_2 - q_3q_3) * my
            + 2.0f * (q_2q_3 - q_0q_1) * mz;
        float hz = 2.0f * (q_1q_3 - q_0q_2) * mx
            + 2.0f * (q_2q_3 + q_0q_1) * my
            + (q_0q_0 - q_1q_1 - q_2q_2 + q_3q_3) * mz;

        float bN = sqrtf(hx * hx + hy * hy);
        float bz = hz;

        // w = R_n2b·[0, bN, bz]
        float wx = 2.0f * (q_1q_2 + q_0q_3) * bN
            + 2.0f * (q_1q_3 - q_0q_2) * bz;
        float wy = (q_0q_0 - q_1q_1 + q_2q_2 - q_3q_3) * bN
            + 2.0f * (q_2q_3 + q_0q_1) * bz;
        float wz = 2.0f * (q_2q_3 - q_0q_1) * bN
            + (q_0q_0 - q_1q_1 - q_2q_2 + q_3q_3) * bz;

        ex_m = my * wz - mz * wy;
        ey_m = mz * wx - mx * wz;
        ez_m = mx * wy - my * wx;
    }

    /* ======= PI控制器补偿角速度 ======= */
    float gx_corr = gx + Kp * ex_a + KpMag * ex_m;
    float gy_corr = gy + Kp * ey_a + KpMag * ey_m;
    float gz_corr = gz + Kp * ez_a + KpMag * ez_m;

    if (Ki > 0.0f) {
        *ix += Ki * (ex_a + ex_m) * dt;
        *iy += Ki * (ey_a + ey_m) * dt;
        *iz += Ki * (ez_a + ez_m) * dt;
        gx_corr += *ix;
        gy_corr += *iy;
        gz_corr += *iz;
    }

    /* ======= 四元数积分（一阶龙格-库塔） ======= */
    gx_corr *= 0.5f * dt;
    gy_corr *= 0.5f * dt;
    gz_corr *= 0.5f * dt;

    float q_0_ = *q_0, q_1_ = *q_1, q_2_ = *q_2, q_3_ = *q_3;

    *q_0 = q_0_ + (-q_1_ * gx_corr - q_2_ * gy_corr - q_3_ * gz_corr);
    *q_1 = q_1_ + (q_0_ * gx_corr + q_2_ * gz_corr - q_3_ * gy_corr);
    *q_2 = q_2_ + (q_0_ * gy_corr - q_1_ * gz_corr + q_3_ * gx_corr);
    *q_3 = q_3_ + (q_0_ * gz_corr + q_1_ * gy_corr - q_2_ * gx_corr);

    // 归一化
    norm = inv_sqrt((*q_0) * (*q_0) + (*q_1) * (*q_1) +
        (*q_2) * (*q_2) + (*q_3) * (*q_3));
    *q_0 *= norm;  *q_1 *= norm;
    *q_2 *= norm;  *q_3 *= norm;
}
    /*----------------------------------------------------------------------
     *  MadgwickAHRSupdate9DOF — (ENU + 右前上)
     *
     *  约定:
     *    导航系: East-North-Up (ENU)
     *    体轴系: Right-Front-Up (RFU)
     *    四元数: q_0=w, q_1=x, q_2=y, q_3=z  (表示 R_b2n, 体→导航)
     *    旋转顺序: ZYX 内旋 (yaw→pitch→roll)
     *
     *  修正内容:
     *    1. 加速度计目标: f_a[2] = 1-2(q_1²+q_2²) - az  (ENU下 az=+1g)
     *    2. 磁力计参考: b = [0, B, Hz]  (ENU下水平分量沿North=第二轴)
     *--------------------------------------------------------------------*/
    void MadgwickAHRSupdate9DOF(
        float gx, float gy, float gz,
        float ax, float ay, float az,
        float mx, float my, float mz,
        float dt,
        float beta,
        float* q_0, float* q_1, float* q_2, float* q_3)
    {
        float recipNorm;
        float s0, s1, s2, s3;
        float qDot0, qDot1, qDot2, qDot3;
        float _2q_0, _2q_1, _2q_2, _2q_3;
        float q_0q_0, q_0q_1, q_0q_2, q_0q_3;
        float q_1q_1, q_1q_2, q_1q_3;
        float q_2q_2, q_2q_3, q_3q_3;
        float hx, hy, B, Hz;
        float fa0, fa1, fa2;
        float fb0, fb1, fb2;

        gx *= DEG_TO_RAD;  gy *= DEG_TO_RAD;  gz *= DEG_TO_RAD;

        /*======= 预计算 =======*/
        _2q_0 = 2.0f * (*q_0);  _2q_1 = 2.0f * (*q_1);
        _2q_2 = 2.0f * (*q_2);  _2q_3 = 2.0f * (*q_3);
        q_0q_0 = (*q_0) * (*q_0);  q_0q_1 = (*q_0) * (*q_1);
        q_0q_2 = (*q_0) * (*q_2);  q_0q_3 = (*q_0) * (*q_3);
        q_1q_1 = (*q_1) * (*q_1);  q_1q_2 = (*q_1) * (*q_2);
        q_1q_3 = (*q_1) * (*q_3);
        q_2q_2 = (*q_2) * (*q_2);  q_2q_3 = (*q_2) * (*q_3);
        q_3q_3 = (*q_3) * (*q_3);

        /*======= 陀螺仪四元数微分 =======*/
        qDot0 = 0.5f * (-(*q_1) * gx - (*q_2) * gy - (*q_3) * gz);
        qDot1 = 0.5f * ((*q_0) * gx + (*q_2) * gz - (*q_3) * gy);
        qDot2 = 0.5f * ((*q_0) * gy - (*q_1) * gz + (*q_3) * gx);
        qDot3 = 0.5f * ((*q_0) * gz + (*q_1) * gy - (*q_2) * gx);

        /*======= 梯度下降修正 =======*/
        if (!((ax == 0.0f) && (ay == 0.0f) && (az == 0.0f)))
        {
            /*--- 归一化加速度计 ---*/
            recipNorm = inv_sqrt(ax * ax + ay * ay + az * az);
            ax *= recipNorm;  ay *= recipNorm;  az *= recipNorm;

            /*--- 归一化磁力计 ---*/
            recipNorm = inv_sqrt(mx * mx + my * my + mz * mz);
            mx *= recipNorm;  my *= recipNorm;  mz *= recipNorm;

            /*--- h = R_b2n · m (磁力计旋转到导航系) ---*/
            hx = (q_0q_0 + q_1q_1 - q_2q_2 - q_3q_3) * mx
                + 2.0f * (q_1q_2 - q_0q_3) * my
                + 2.0f * (q_1q_3 + q_0q_2) * mz;
            hy = 2.0f * (q_1q_2 + q_0q_3) * mx
                + (q_0q_0 - q_1q_1 + q_2q_2 - q_3q_3) * my
                + 2.0f * (q_2q_3 - q_0q_1) * mz;

            /*--- ENU 参考磁场: b = [0, B, Hz] ---*/
            /*  B = 水平分量幅值 (沿North), Hz = 垂直分量 (沿Up) */
            B = sqrtf(hx * hx + hy * hy);
            Hz = 2.0f * (q_1q_3 - q_0q_2) * mx
                + 2.0f * (q_2q_3 + q_0q_1) * my
                + (q_0q_0 - q_1q_1 - q_2q_2 + q_3q_3) * mz;

            /*=== 加速度计目标函数 ===*/
            /* f_a = R_n2b·[0,0,1] - a        */
            /*     = R_b2n^T·[0,0,1] - a       */
            /*     = [2(q_1q_3-q_0q_2),            */
            /*        2(q_0q_1+q_2q_3),            */
            /*        1-2(q_1²+q_2²)] - a        */
            fa0 = _2q_1 * (*q_3) - _2q_0 * (*q_2) - ax;
            fa1 = _2q_0 * (*q_1) + _2q_2 * (*q_3) - ay;
            fa2 = 2.0f * (0.5f - q_1q_1 - q_2q_2) - az;  /* ★ ENU: -az */

            /*=== 磁力计目标函数 ===*/
            /* f_b = R_n2b·[0,B,Hz] - m       */
            /*     = R_b2n^T·[0,B,Hz] - m      */
            /*  行0: R_b2n[1][0]*B + R_b2n[2][0]*Hz */
            /*  行1: R_b2n[1][1]*B + R_b2n[2][1]*Hz */
            /*  行2: R_b2n[1][2]*B + R_b2n[2][2]*Hz */
            fb0 = 2.0f * (q_1q_2 + q_0q_3) * B + 2.0f * (q_1q_3 - q_0q_2) * Hz - mx;  /* ★ ENU */
            fb1 = 2.0f * (0.5f - q_1q_1 - q_3q_3) * B + 2.0f * (q_2q_3 + q_0q_1) * Hz - my;
            fb2 = 2.0f * (q_2q_3 - q_0q_1) * B + 2.0f * (0.5f - q_1q_1 - q_2q_2) * Hz - mz;

            /*=== 梯度 s = J^T · f ===*/
            /* 加速度计雅可比 (紧凑形式, 0.5视为常数): */
            /*   J_a = [-2q_2   2q_3  -2q_0   2q_1 ]        */
            /*         [ 2q_1   2q_0   2q_3   2q_2 ]        */
            /*         [  0   -4q_1  -4q_2    0  ]        */
            /*                                             */
            /* 磁力计雅可比 (B, Hz 视为常数):             */
            /*   ∂fb0/∂q = [2Bq_3-2Hzq_2, 2Bq_2+2Hzq_3,     */
            /*              2Bq_1-2Hzq_0, 2Bq_0+2Hzq_1]       */
            /*   ∂fb1/∂q = [2Hzq_1, -4Bq_1+2Hzq_0,          */
            /*              2Hzq_3, -4Bq_3+2Hzq_2]            */
            /*   ∂fb2/∂q = [-2Bq_1, -2Bq_0-4Hzq_1,           */
            /*              2Bq_3-4Hzq_2, 2Bq_2]              */

            /*--- ∂/∂q_0 ---*/
            s0 = -_2q_2 * fa0 + _2q_1 * fa1
                + (2.0f * B * (*q_3) - 2.0f * Hz * (*q_2)) * fb0
                + (2.0f * Hz * (*q_1)) * fb1
                + (-2.0f * B * (*q_1)) * fb2;

            /*--- ∂/∂q_1 ---*/
            s1 = _2q_3 * fa0 + _2q_0 * fa1 - 4.0f * (*q_1) * fa2
                + (2.0f * B * (*q_2) + 2.0f * Hz * (*q_3)) * fb0
                + (-4.0f * B * (*q_1) + 2.0f * Hz * (*q_0)) * fb1
                + (-2.0f * B * (*q_0) - 4.0f * Hz * (*q_1)) * fb2;

            /*--- ∂/∂q_2 ---*/
            s2 = -_2q_0 * fa0 + _2q_3 * fa1 - 4.0f * (*q_2) * fa2
                + (2.0f * B * (*q_1) - 2.0f * Hz * (*q_0)) * fb0
                + (2.0f * Hz * (*q_3)) * fb1
                + (2.0f * B * (*q_3) - 4.0f * Hz * (*q_2)) * fb2;

            /*--- ∂/∂q_3 ---*/
            s3 = _2q_1 * fa0 + _2q_2 * fa1
                + (2.0f * B * (*q_0) + 2.0f * Hz * (*q_1)) * fb0
                + (-4.0f * B * (*q_3) + 2.0f * Hz * (*q_2)) * fb1
                + (2.0f * B * (*q_2)) * fb2;

            /*--- 归一化梯度 ---*/
            recipNorm = inv_sqrt(s0 * s0 + s1 * s1 + s2 * s2 + s3 * s3);
            s0 *= recipNorm;  s1 *= recipNorm;
            s2 *= recipNorm;  s3 *= recipNorm;

            /*--- 施加修正 ---*/
            qDot0 -= beta * s0;  qDot1 -= beta * s1;
            qDot2 -= beta * s2;  qDot3 -= beta * s3;
        }

        /*======= 积分 =======*/
        *q_0 += qDot0 * dt;  *q_1 += qDot1 * dt;
        *q_2 += qDot2 * dt;  *q_3 += qDot3 * dt;

        /*======= 归一化四元数 =======*/
        recipNorm = inv_sqrt((*q_0) * (*q_0) + (*q_1) * (*q_1)
            + (*q_2) * (*q_2) + (*q_3) * (*q_3));
        *q_0 *= recipNorm;  *q_1 *= recipNorm;
        *q_2 *= recipNorm;  *q_3 *= recipNorm;
    }

/*======================================================================
 *  EKF_AHRSupdate9DOF — 扩展卡尔曼滤波 9轴姿态解算
 *
 *  状态: x = [qw, qx, qy, qz, bx, by, bz]
 *         四元数(4) + 陀螺仪零偏(3)   共7维
 *
 *  坐标系: ENU导航系, RFU机体系, ZYX内旋
 *  四元数: qw=w, qx=x, qy=y, qz=z   表示 R_b2n (体→导航)
 *
 *  预测模型:
 *    q̇ = ½·Ω(ω_measured − b)·q        四元数运动学
 *    ḃ = 0                             零偏随机游走
 *
 *  观测模型:
 *    z_a = R_b2n^T · [0, 0, 1]        加速度计 (归一化重力方向)
 *    z_m = R_b2n^T · [0, Bn, Hz]      磁力计   (倾斜补偿参考磁场)
 *
 *  可调参数:
 *    sigma_g  陀螺仪噪声 (rad/s)           建议 0.01 ~ 0.05
 *    sigma_b  零偏驱动噪声 (rad/s/√s)       建议 0.0001 ~ 0.005
 *    sigma_a  加速度计量测噪声 (归一化后)    建议 0.05 ~ 0.5
 *    sigma_m  磁力量测噪声 (归一化后)        建议 0.1 ~ 1.0
 *======================================================================*/
void EKF_AHRSupdate9DOF(
    float gx, float gy, float gz,              // 陀螺仪  deg/s
    float ax, float ay, float az,              // 加速度计 g
    float mx, float my, float mz,              // 磁力计  (与初始化同单位)
    float dt,                                  // 步长    s
    float* q_0, float* q_1, float* q_2, float* q_3)  // 四元数 输入/输出
{
    /* ==================== 内部持久状态 ==================== */
    static Matrix<float, 7, 1> x;              // 状态向量 [q, bias]
    static Matrix<float, 7, 7> P;              // 误差协方差
    static bool inited = false;

    /* ==================== 噪声参数 (按传感器实际标定调整) ==================== */
    static const float sigma_g = 0.00005f;        // 陀螺仪角速度噪声   rad/s
    static const float sigma_b = 0.001f;       // 零偏随机游走   rad/s per √s
    static const float sigma_a = 0.025f;        // 加速度计量测噪声   (归一化)
    static const float sigma_m = 0.005f;        // 磁力计量测噪声     (归一化)


    /* ==================== 首次调用: 初始化 ==================== */
    if (!inited)
    {
        x << *q_0, * q_1, * q_2, * q_3, 0, 0, 0;

        P.setZero();
        P(0, 0) = P(1, 1) = P(2, 2) = P(3, 3) = 0.005f;   // 四元数初始不确定度
        P(4, 4) = P(5, 5) = P(6, 6) = 0.01f;              // 零偏初始不确定度 (rad/s)²

        inited = true;
        return;     // 首帧跳过, 等待外部四元数就绪
    }

    /* ==================== 同步外部四元数 ==================== */
    x(0) = *q_0;  x(1) = *q_1;  x(2) = *q_2;  x(3) = *q_3;

    float qw = x(0), qx = x(1), qy = x(2), qz = x(3);
    float bx = x(4), by = x(5), bz = x(6);

    /* 零偏补偿后角速度 (rad/s) */
    float wx = gx * DEG_TO_RAD - bx;
    float wy = gy * DEG_TO_RAD - by;
    float wz = gz * DEG_TO_RAD - bz;

    /*======================================================================
     *  q(k+1) = q(k) + 0.5·Ω(ω−b)·q·dt
     *  b(k+1) = b(k)
     *======================================================================*/

     /*--- 1. 状态预测 (一阶欧拉积分) ---*/
    Matrix<float, 7, 1> xp;
    xp(0) = qw + 0.5f * (-qx * wx - qy * wy - qz * wz) * dt;
    xp(1) = qx + 0.5f * (qw * wx + qy * wz - qz * wy) * dt;
    xp(2) = qy + 0.5f * (qw * wy - qx * wz + qz * wx) * dt;
    xp(3) = qz + 0.5f * (qw * wz + qx * wy - qy * wx) * dt;
    xp(4) = bx;   // 零偏保持
    xp(5) = by;
    xp(6) = bz;

    /* 四元数归一化 */
    float qn = inv_sqrt(xp(0) * xp(0) + xp(1) * xp(1) + xp(2) * xp(2) + xp(3) * xp(3));
    xp(0) *= qn;  xp(1) *= qn;  xp(2) *= qn;  xp(3) *= qn;

    /*--- 2. 状态转移雅可比 F = ∂f/∂x  (7×7) ---*/
    /*
     *   F = [ ∂q̇/∂q   ∂q̇/∂b ]     ∂q̇/∂q = I₄ + 0.5·dt·Ω(ω)
     *       [  0₃ₓ₄     I₃   ]     ∂q̇/∂b = 0.5·dt·[q1,q2,q3; −q0,q3,−q2; …]
     */
    Matrix<float, 7, 7> F = Matrix<float, 7, 7>::Identity();

    // ---- ∂q̇/∂q  (Ω(ω) 的离散化) ----
    F(0, 1) = -0.5f * wx * dt;   F(0, 2) = -0.5f * wy * dt;   F(0, 3) = -0.5f * wz * dt;
    F(1, 0) = 0.5f * wx * dt;   F(1, 2) = 0.5f * wz * dt;   F(1, 3) = -0.5f * wy * dt;
    F(2, 0) = 0.5f * wy * dt;   F(2, 1) = -0.5f * wz * dt;   F(2, 3) = 0.5f * wx * dt;
    F(3, 0) = 0.5f * wz * dt;   F(3, 1) = 0.5f * wy * dt;   F(3, 2) = -0.5f * wx * dt;

    // ---- ∂q̇/∂b  (零偏如何影响四元数预测) ----
    F(0, 4) = 0.5f * qx * dt;   F(0, 5) = 0.5f * qy * dt;   F(0, 6) = 0.5f * qz * dt;
    F(1, 4) = -0.5f * qw * dt;   F(1, 5) = 0.5f * qz * dt;   F(1, 6) = -0.5f * qy * dt;
    F(2, 4) = -0.5f * qz * dt;   F(2, 5) = -0.5f * qw * dt;   F(2, 6) = 0.5f * qx * dt;
    F(3, 4) = 0.5f * qy * dt;   F(3, 5) = -0.5f * qx * dt;   F(3, 6) = -0.5f * qw * dt;
    // ∂b/∂q = 0,  ∂b/∂b = I₃  (Identity 已设置)

    /*--- 3. 过程噪声协方差 Q (7×7) ---*/
    /*
     *  陀螺仪噪声 n_g 通过四元数运动学映射到状态:
     *    δq = −0.5·dt·Ω(n_g)·q = Gq · n_g
     *
     *  Gq = 0.5·dt · [ qx   qy   qz  ]      (4×3)
     *                 [−qw   qz  −qy  ]
     *                 [−qz  −qw   qx  ]
     *                 [ qy  −qx  −qw  ]
     *
     *  Qq = σ_g² · Gq · Gqᵀ     (已证明 = σ_g²·(0.5dt)²·(I₄ − q·qᵀ))
     *  Qb = σ_b² · dt · I₃       (随机游走离散化)
     */
    Matrix<float, 4, 3> Gq;
    Gq << qx, qy, qz,
        -qw, qz, -qy,
        -qz, -qw, qx,
        qy, -qx, -qw;
    Gq *= 0.5f * dt;

    Matrix<float, 4, 4> Qq = (sigma_g * sigma_g) * (Gq * Gq.transpose());
    Matrix<float, 3, 3> Qb = (sigma_b * sigma_b * dt) * Matrix<float, 3, 3>::Identity();

    Matrix<float, 7, 7> Q = Matrix<float, 7, 7>::Zero();
    Q.block<4, 4>(0, 0) = Qq;
    Q.block<3, 3>(4, 4) = Qb;

    /*--- 4. 预测协方差 ---*/
    Matrix<float, 7, 7> Pp = F * P * F.transpose() + Q;

    /*======================================================================
     *  z_a = R_b2n^T · [0,0,1]    加速度计
     *  z_m = R_b2n^T · [0,B,Hz]   磁力计
     *======================================================================*/

     /*--- 检测量测有效性 ---*/
    float an2 = ax * ax + ay * ay + az * az;
    float mn2 = mx * mx + my * my + mz * mz;
    bool ok_a = (an2 > 0.25f);                 // |a| > 0.5 g 才可信
    bool ok_m = (mn2 > 1.0f);                  // |m| > 1 (单位取决于传感器)

    if (!ok_a && !ok_m)                        // 无有效量测 → 仅传播预测
    {
        x = xp;  P = Pp;
        *q_0 = x(0);  *q_1 = x(1);  *q_2 = x(2);  *q_3 = x(3);
        return;
    }

    /*--- 归一化量测 ---*/
    float ai = inv_sqrt(an2);
    float axn = ax * ai, ayn = ay * ai, azn = az * ai;

    float mi = inv_sqrt(mn2);
    float mxn = mx * mi, myn = my * mi, mzn = mz * mi;

    /*--- 用预测四元数计算倾斜补偿参考磁场 ---*/
    qw = xp(0);  qx = xp(1);  qy = xp(2);  qz = xp(3);
    float qwqw = qw * qw, qwqx = qw * qx, qwqy = qw * qy, qwqz = qw * qz;
    float qxqx = qx * qx, qxqy = qx * qy, qxqz = qx * qz;
    float qyqy = qy * qy, qyqz = qy * qz, qzqz = qz * qz;

    //  h = R_b2n · m  (磁力计旋转到导航系)
    float h_nav_x = (qwqw + qxqx - qyqy - qzqz) * mxn
        + 2.0f * (qxqy - qwqz) * myn
        + 2.0f * (qxqz + qwqy) * mzn;
    float h_nav_y = 2.0f * (qxqy + qwqz) * mxn
        + (qwqw - qxqx + qyqy - qzqz) * myn
        + 2.0f * (qyqz - qwqx) * mzn;

    float Bn = sqrtf(h_nav_x * h_nav_x + h_nav_y * h_nav_y);    // 水平分量幅值 (ENU → North)
    float Hz = 2.0f * (qxqz - qwqy) * mxn                          // 垂直分量   (ENU → Up)
        + 2.0f * (qyqz + qwqx) * myn
        + (qwqw - qxqx - qyqy + qzqz) * mzn;

    /*--- 预测量测: 加速度计  h_a = R_b2n^T · [0,0,1] ---*/
    Matrix<float, 3, 1> ha;
    ha(0) = 2.0f * (qxqz - qwqy);
    ha(1) = 2.0f * (qwqx + qyqz);
    ha(2) = qwqw - qxqx - qyqy + qzqz;       // = 1 − 2(qx²+qy²)

    /*--- 预测量测: 磁力计  h_m = R_b2n^T · [0, Bn, Hz] ---*/
    Matrix<float, 3, 1> hm;
    hm(0) = 2.0f * (qxqy + qwqz) * Bn + 2.0f * (qxqz - qwqy) * Hz;
    hm(1) = (qwqw - qxqx + qyqy - qzqz) * Bn + 2.0f * (qyqz + qwqx) * Hz;
    hm(2) = 2.0f * (qyqz - qwqx) * Bn + (qwqw - qxqx - qyqy + qzqz) * Hz;

    /*--- 新息 y = z − h ---*/
    Matrix<float, 6, 1> z, h, y;
    z << axn, ayn, azn, mxn, myn, mzn;
    h << ha, hm;
    y = z - h;

    /*--- 量测雅可比 H (6×7) ---*/
    /*
     *  H = [ ∂h_a/∂q  0₃ₓ₃ ]     加速度计部分
     *      [ ∂h_m/∂q  0₃ₓ₃ ]     磁力计部分
     *      ( ∂h/∂b = 0, 因为量测不直接依赖零偏 )
     *
     *  ∂h_a/∂q:
     *    h_a = [2(qxqz−qwqy),  2(qwqx+qyqz),  qw²−qx²−qy²+qz²]
     */
    Matrix<float, 6, 7> H = Matrix<float, 6, 7>::Zero();

    // ---- ∂h_a / ∂q ----
    H(0, 0) = -2.0f * qy;   H(0, 1) = 2.0f * qz;   H(0, 2) = -2.0f * qw;   H(0, 3) = 2.0f * qx;
    H(1, 0) = 2.0f * qx;   H(1, 1) = 2.0f * qw;   H(1, 2) = 2.0f * qz;   H(1, 3) = 2.0f * qy;
    H(2, 0) = 2.0f * qw;   H(2, 1) = -2.0f * qx;   H(2, 2) = -2.0f * qy;   H(2, 3) = 2.0f * qz;

    // ---- ∂h_m / ∂q  (Bn, Hz 视为常数, 标准EKF线性化) ----
    H(3, 0) = 2.0f * Bn * qz - 2.0f * Hz * qy;
    H(3, 1) = 2.0f * Bn * qy + 2.0f * Hz * qz;
    H(3, 2) = 2.0f * Bn * qx - 2.0f * Hz * qw;
    H(3, 3) = 2.0f * Bn * qw + 2.0f * Hz * qx;

    H(4, 0) = 2.0f * qw * Bn + 2.0f * qx * Hz;
    H(4, 1) = -2.0f * qx * Bn + 2.0f * qw * Hz;
    H(4, 2) = 2.0f * qy * Bn + 2.0f * qz * Hz;
    H(4, 3) = -2.0f * qz * Bn + 2.0f * qy * Hz;

    H(5, 0) = -2.0f * qx * Bn + 2.0f * qw * Hz;
    H(5, 1) = -2.0f * qw * Bn - 2.0f * qx * Hz;
    H(5, 2) = 2.0f * qz * Bn - 2.0f * qy * Hz;
    H(5, 3) = 2.0f * qy * Bn + 2.0f * qz * Hz;

    /*--- 量测噪声 R (6×6) ---*/
    /*
     *  传感器不可用时对应噪声方差设为1e6, 等效于忽略该量测
     */
    float sa2 = ok_a ? (sigma_a * sigma_a) : 1e6f;
    float sm2 = ok_m ? (sigma_m * sigma_m) : 1e6f;

    Matrix<float, 6, 6> R = Matrix<float, 6, 6>::Zero();
    R(0, 0) = R(1, 1) = R(2, 2) = sa2;
    R(3, 3) = R(4, 4) = R(5, 5) = sm2;

    /*--- 卡尔曼增益  K = Pp·Hᵀ·(H·Pp·Hᵀ+R)⁻¹ ---*/
    Matrix<float, 6, 6> S = H * Pp * H.transpose() + R;
    Matrix<float, 7, 6> K = Pp * H.transpose() * S.inverse();

    /*--- 状态更新 ---*/
    Matrix<float, 7, 1> xu = xp + K * y;

    /* 四元数归一化 */
    qn = inv_sqrt(xu(0) * xu(0) + xu(1) * xu(1) + xu(2) * xu(2) + xu(3) * xu(3));
    xu(0) *= qn;  xu(1) *= qn;  xu(2) *= qn;  xu(3) *= qn;

    /*--- 协方差更新 (Joseph 形式, 保证正定性) ---*/
    /*
     *  P = (I−KH)·Pp·(I−KH)ᵀ + K·R·Kᵀ
     */
    Matrix<float, 7, 7> I7 = Matrix<float, 7, 7>::Identity();
    Matrix<float, 7, 7> IKH = I7 - K * H;
    P = IKH * Pp * IKH.transpose() + K * R * K.transpose();

    /*--- 存储并输出 ---*/
    x = xu;
    *q_0 = x(0);  *q_1 = x(1);  *q_2 = x(2);  *q_3 = x(3);
}

/*======================================================================
 *  AEKF_AHRSupdate9DOF — 自适应扩展卡尔曼滤波 9轴姿态解算
 *
 *  ★ 新增三个自适应机制:
 *     ① 传感器质量评估 → 动态调节 R (量测噪声)
 *        加速度: |a|偏离1g越大 → sigma_a越大 → 抑制roll/pitch抖动
 *        磁力计: |m|偏离参考越大 → sigma_m越大 → 抑制yaw抖动
 *     ② NIS卡方门限 → 软拒绝突变异常量测 (抗瞬间干扰)
 *     ③ 新息一致性监测 → 动态调节 Q (过程噪声)
 *        新息持续偏大 → Q↑ → 允许更快收敛
 *        新息持续偏小 → Q↓ → 更平滑
 *
 *  状态: x = [qw, qx, qy, qz, bx, by, bz]   共7维
 *  坐标系: ENU导航系, RFU机体系, ZYX内旋
 *  四元数: qw=w, qx=x, qy=y, qz=z
 * 
 * 参数		   默认值	    调大效果			调小效果		    什么时候调
 * ACCEL_K		20	    动态时更快抑制加速度计	动态响应更灵敏	    roll/pitch运动时还抖
 * MAG_K		5	    磁干扰时更快抑制磁力计	磁干扰响应更灵敏	yaw靠近铁磁物还抖
 * NIS_GATE		15	    允许更大异常通过		更激进地拒绝异常	误拒绝正常数据时↑ / 漏过干扰时↓
 * Q_UP_RATE	1.05	Q放大更快		        Q放大更慢	        收敛太慢时↑
 * Q_DOWN_RATE	0.98	Q缩小更慢(更保守)		Q缩小更快	        收敛后还飘时↓
 * Q_SCALE_MAX	50	    允许Q更大范围放大		限制Q放大	        基本不用调
 * MAG_REF_A	0.01	磁参考更快跟踪变化		磁参考更稳定	    环境磁场经常变化时↑
 *======================================================================*/
void AEKF_AHRSupdate9DOF(
    float gx, float gy, float gz,
    float ax, float ay, float az,
    float mx, float my, float mz,
    float dt,
    float* q_0, float* q_1, float* q_2, float* q_3)
{
    /* ==================== 持久状态 ==================== */
    static Matrix<float, 7, 1> x;
    static Matrix<float, 7, 7> P;
    static bool inited = false;

    /* ★ 自适应状态 */
    static float nis_ema = 6.0f;   // NIS指数滑动平均 (初始化为期望值)
    static float q_scale = 1.0f;   // Q自适应缩放因子
    static float mag_mag_ref = 0.0f;   // 磁力计幅值参考基准
    static int   step_cnt = 0;      // 步数计数器

    /* ==================== 基准噪声参数 (保持你原来的值) ==================== */
    static const float sigma_g_nom = 0.00005f;//陀螺仪噪声
    static const float sigma_b_nom = 0.0001f;//陀螺仪零偏漂移速度
    static const float sigma_a_nom = 0.01f;//加速度噪声
    static const float sigma_m_nom = 0.005f;//磁力计噪声
    /* ★ 自适应超参数 */
    static const float ACCEL_K = 22.0f;    // 加速度偏离1g惩罚系数
    static const float MAG_K = 5.0f;     // 磁力计幅值偏离惩罚系数
    static const float MAG_REF_A = 0.01f;    // 磁力计参考幅值EMA系数

    static const float NIS_EMA_A = 0.02f;    // NIS EMA遗忘因子 (~50步时间常数)
    static const float NIS_EXPECT = 6.0f;     // NIS理论期望值 = 量测维度
    static const float NIS_GATE = 15.0f;    // 卡方门限 (6DOF, ~99.5%置信)

    static const float Q_UP_RATE = 1.05f;    // Q放大倍率
    static const float Q_DOWN_RATE = 0.99f;    // Q缩小倍率
    static const float Q_SCALE_MIN = 0.5f;     // Q缩放下限
    static const float Q_SCALE_MAX = 50.0f;    // Q缩放上限
    static const float Q_DRIFT_RATE = 0.999f;   // Q缓慢回退至1.0的速率
    static const int   WARMUP = 100;       // 自适应预热步数

    /* ==================== 首次调用: 初始化 ==================== */
    if (!inited)
    {
        x << *q_0, * q_1, * q_2, * q_3, 0, 0, 0;

        P.setZero();
        P(0, 0) = P(1, 1) = P(2, 2) = P(3, 3) = 0.005f;
        P(4, 4) = P(5, 5) = P(6, 6) = 0.01f;

        /* ★ 初始化自适应状态 */
        nis_ema = NIS_EXPECT;
        q_scale = 1.0f;
        mag_mag_ref = 0.0f;
        step_cnt = 0;

        inited = true;
        return;
    }

    step_cnt++;

    /*======================================================================
     *  ★ ① 传感器质量评估 → 动态 σ_a, σ_m
     *
     *  核心思想: 传感器可信度取决于当前量测是否物理合理
     *    - 加速度计: 只有纯重力时(静止/匀速)才准确
     *      |a|偏离1g越多 → 越不信任 → sigma_a越大
     *    - 磁力计: 只有远离铁磁干扰时才准确
     *      |m|偏离历史参考越多 → 越不信任 → sigma_m越大
     *======================================================================*/
    float a_mag = sqrtf(ax * ax + ay * ay + az * az);
    float m_mag = sqrtf(mx * mx + my * my + mz * mz);

    /*--- 加速度: |a|偏离1g → 动态运动/线性加速度检测 ---*/
    float a_err = fabsf(a_mag - 1.0f);
    float sigma_a = sigma_a_nom * (1.0f + ACCEL_K * a_err * a_err);

    /*--- 磁力计: |m|偏离参考幅值 → 磁干扰检测 ---*/
    if (mag_mag_ref < 1.0f)
        mag_mag_ref = m_mag;   // 首次赋值
    mag_mag_ref = MAG_REF_A * m_mag + (1.0f - MAG_REF_A) * mag_mag_ref;  // 缓慢跟踪
    float m_err = fabsf(m_mag - mag_mag_ref) / (mag_mag_ref + 1e-6f);
    float sigma_m = sigma_m_nom * (1.0f + MAG_K * m_err * m_err);

    /* 安全上限, 防止数值爆炸 */
    if (sigma_a > sigma_a_nom * 200.0f) sigma_a = sigma_a_nom * 200.0f;
    if (sigma_m > sigma_m_nom * 200.0f) sigma_m = sigma_m_nom * 200.0f;

    /*======================================================================
     *  ② 状态预测 (与原版完全相同)
     *======================================================================*/
    x(0) = *q_0;  x(1) = *q_1;  x(2) = *q_2;  x(3) = *q_3;

    float qw = x(0), qx = x(1), qy = x(2), qz = x(3);
    float bx = x(4), by = x(5), bz = x(6);

    float wx = gx * DEG_TO_RAD - bx;
    float wy = gy * DEG_TO_RAD - by;
    float wz = gz * DEG_TO_RAD - bz;

    Matrix<float, 7, 1> xp;
    xp(0) = qw + 0.5f * (-qx * wx - qy * wy - qz * wz) * dt;
    xp(1) = qx + 0.5f * (qw * wx + qy * wz - qz * wy) * dt;
    xp(2) = qy + 0.5f * (qw * wy - qx * wz + qz * wx) * dt;
    xp(3) = qz + 0.5f * (qw * wz + qx * wy - qy * wx) * dt;
    xp(4) = bx;  xp(5) = by;  xp(6) = bz;

    float qn = inv_sqrt(xp(0) * xp(0) + xp(1) * xp(1) + xp(2) * xp(2) + xp(3) * xp(3));
    xp(0) *= qn;  xp(1) *= qn;  xp(2) *= qn;  xp(3) *= qn;

    /*--- 状态转移雅可比 F ---*/
    Matrix<float, 7, 7> F = Matrix<float, 7, 7>::Identity();
    F(0, 1) = -0.5f * wx * dt;  F(0, 2) = -0.5f * wy * dt;  F(0, 3) = -0.5f * wz * dt;
    F(1, 0) = 0.5f * wx * dt;  F(1, 2) = 0.5f * wz * dt;  F(1, 3) = -0.5f * wy * dt;
    F(2, 0) = 0.5f * wy * dt;  F(2, 1) = -0.5f * wz * dt;  F(2, 3) = 0.5f * wx * dt;
    F(3, 0) = 0.5f * wz * dt;  F(3, 1) = 0.5f * wy * dt;  F(3, 2) = -0.5f * wx * dt;
    F(0, 4) = 0.5f * qx * dt;  F(0, 5) = 0.5f * qy * dt;  F(0, 6) = 0.5f * qz * dt;
    F(1, 4) = -0.5f * qw * dt;  F(1, 5) = 0.5f * qz * dt;  F(1, 6) = -0.5f * qy * dt;
    F(2, 4) = -0.5f * qz * dt;  F(2, 5) = -0.5f * qw * dt;  F(2, 6) = 0.5f * qx * dt;
    F(3, 4) = 0.5f * qy * dt;  F(3, 5) = -0.5f * qx * dt;  F(3, 6) = -0.5f * qw * dt;

    /*--- ★ 过程噪声 Q (加入q_scale自适应缩放) ---*/
    Matrix<float, 4, 3> Gq;
    Gq << qx, qy, qz,
        -qw, qz, -qy,
        -qz, -qw, qx,
        qy, -qx, -qw;
    Gq *= 0.5f * dt;

    float sg2 = sigma_g_nom * sigma_g_nom * q_scale;
    float sb2 = sigma_b_nom * sigma_b_nom * q_scale;

    Matrix<float, 7, 7> Q = Matrix<float, 7, 7>::Zero();
    Q.block<4, 4>(0, 0) = sg2 * (Gq * Gq.transpose());
    Q.block<3, 3>(4, 4) = sb2 * dt * Matrix<float, 3, 3>::Identity();

    Matrix<float, 7, 7> Pp = F * P * F.transpose() + Q;

    /*======================================================================
     *  ③ 量测处理
     *======================================================================*/
    float an2 = ax * ax + ay * ay + az * az;
    float mn2 = mx * mx + my * my + mz * mz;
    bool ok_a = (an2 > 0.25f);
    bool ok_m = (mn2 > 1.0f);

    if (!ok_a && !ok_m)
    {
        x = xp;  P = Pp;
        *q_0 = x(0);  *q_1 = x(1);  *q_2 = x(2);  *q_3 = x(3);
        /* 无量测时缓慢回退q_scale */
        q_scale = Q_DRIFT_RATE * q_scale + (1.0f - Q_DRIFT_RATE) * 1.0f;
        return;
    }

    float ai = inv_sqrt(an2);
    float axn = ax * ai, ayn = ay * ai, azn = az * ai;
    float mi = inv_sqrt(mn2);
    float mxn = mx * mi, myn = my * mi, mzn = mz * mi;

    /*--- 预测量测 ---*/
    qw = xp(0);  qx = xp(1);  qy = xp(2);  qz = xp(3);
    float qwqw = qw * qw, qwqx = qw * qx, qwqy = qw * qy, qwqz = qw * qz;
    float qxqx = qx * qx, qxqy = qx * qy, qxqz = qx * qz;
    float qyqy = qy * qy, qyqz = qy * qz, qzqz = qz * qz;

    float h_nav_x = (qwqw + qxqx - qyqy - qzqz) * mxn + 2 * (qxqy - qwqz) * myn + 2 * (qxqz + qwqy) * mzn;
    float h_nav_y = 2 * (qxqy + qwqz) * mxn + (qwqw - qxqx + qyqy - qzqz) * myn + 2 * (qyqz - qwqx) * mzn;
    float Bn = sqrtf(h_nav_x * h_nav_x + h_nav_y * h_nav_y);
    float Hz = 2 * (qxqz - qwqy) * mxn + 2 * (qyqz + qwqx) * myn + (qwqw - qxqx - qyqy + qzqz) * mzn;

    Matrix<float, 3, 1> ha, hm;
    ha << 2 * (qxqz - qwqy),
        2 * (qwqx + qyqz),
        qwqw - qxqx - qyqy + qzqz;

    hm << 2 * (qxqy + qwqz) * Bn + 2 * (qxqz - qwqy) * Hz,
        (qwqw - qxqx + qyqy - qzqz)* Bn + 2 * (qyqz + qwqx) * Hz,
        2 * (qyqz - qwqx) * Bn + (qwqw - qxqx - qyqy + qzqz) * Hz;

    Matrix<float, 6, 1> z, h_pred, y;
    z << axn, ayn, azn, mxn, myn, mzn;
    h_pred << ha, hm;
    y = z - h_pred;

    /*======================================================================
     *  ④ 量测雅可比 H + 量测噪声 R (sigma_a, sigma_m已自适应)
     *======================================================================*/
    Matrix<float, 6, 7> H = Matrix<float, 6, 7>::Zero();
    H(0, 0) = -2 * qy;  H(0, 1) = 2 * qz;  H(0, 2) = -2 * qw;  H(0, 3) = 2 * qx;
    H(1, 0) = 2 * qx;  H(1, 1) = 2 * qw;  H(1, 2) = 2 * qz;  H(1, 3) = 2 * qy;
    H(2, 0) = 2 * qw;  H(2, 1) = -2 * qx;  H(2, 2) = -2 * qy;  H(2, 3) = 2 * qz;

    H(3, 0) = 2 * Bn * qz - 2 * Hz * qy;
    H(3, 1) = 2 * Bn * qy + 2 * Hz * qz;
    H(3, 2) = 2 * Bn * qx - 2 * Hz * qw;
    H(3, 3) = 2 * Bn * qw + 2 * Hz * qx;

    H(4, 0) = 2 * qw * Bn + 2 * qx * Hz;
    H(4, 1) = -2 * qx * Bn + 2 * qw * Hz;
    H(4, 2) = 2 * qy * Bn + 2 * qz * Hz;
    H(4, 3) = -2 * qz * Bn + 2 * qy * Hz;

    H(5, 0) = -2 * qx * Bn + 2 * qw * Hz;
    H(5, 1) = -2 * qw * Bn - 2 * qx * Hz;
    H(5, 2) = 2 * qz * Bn - 2 * qy * Hz;
    H(5, 3) = 2 * qy * Bn + 2 * qz * Hz;

    float sa2 = ok_a ? (sigma_a * sigma_a) : 1e6f;
    float sm2 = ok_m ? (sigma_m * sigma_m) : 1e6f;

    Matrix<float, 6, 6> R = Matrix<float, 6, 6>::Zero();
    R(0, 0) = R(1, 1) = R(2, 2) = sa2;
    R(3, 3) = R(4, 4) = R(5, 5) = sm2;

    /*======================================================================
     *  ★ ⑤ NIS门限检测 + Q自适应
     *
     *  NIS (Normalized Innovation Squared):
     *    NIS = yᵀ · S⁻¹ · y
     *    理论期望 E[NIS] = 量测维度 = 6
     *
     *  作用:
     *    - NIS >> 6 持续出现 → 模型不匹配 → 增大Q (允许状态快速变化)
     *    - NIS << 6 持续出现 → 模型过于保守 → 减小Q (更平滑)
     *    - 单次 NIS > 15 → 可能是突变干扰 → 软拒绝 (增大R)
     *======================================================================*/
    Matrix<float, 6, 6> S = H * Pp * H.transpose() + R;
    float nis = (float)(y.transpose() * S.inverse() * y)(0, 0);

    /*--- NIS指数滑动平均 ---*/
    float nis_alpha = (step_cnt < WARMUP) ? 0.1f : NIS_EMA_A;
    nis_ema = nis_alpha * nis + (1.0f - nis_alpha) * nis_ema;

    /*--- ★ Q自适应: 比较NIS_ema与期望值 ---*/
    if (step_cnt > WARMUP)
    {
        if (nis_ema > NIS_EXPECT * 2.0f) {
            /* 新息持续偏大 → 滤波器过于自信 → 增大Q */
            q_scale = fminf(q_scale * Q_UP_RATE, Q_SCALE_MAX);
        }
        else if (nis_ema < NIS_EXPECT * 0.5f) {
            /* 新息持续偏小 → 可以更信任预测 → 减小Q */
            q_scale = fmaxf(q_scale * Q_DOWN_RATE, Q_SCALE_MIN);
        }
    }

    /* Q缓慢回退至1.0, 防止q_scale永久锁死在高值 */
    q_scale = Q_DRIFT_RATE * q_scale + (1.0f - Q_DRIFT_RATE) * 1.0f;
    if (q_scale < Q_SCALE_MIN) q_scale = Q_SCALE_MIN;

    /*--- ★ NIS卡方门限: 软拒绝异常量测 ---*/
    if (nis > NIS_GATE)
    {
        float r_gate = nis / NIS_GATE;   // 膨胀比例
        R(0, 0) *= r_gate;  R(1, 1) *= r_gate;  R(2, 2) *= r_gate;
        R(3, 3) *= r_gate;  R(4, 4) *= r_gate;  R(5, 5) *= r_gate;
        S = H * Pp * H.transpose() + R;  // 重新计算S
    }

    /*======================================================================
     *  ⑥ 标准EKF更新
     *======================================================================*/
    Matrix<float, 7, 6> K = Pp * H.transpose() * S.inverse();

    Matrix<float, 7, 1> xu = xp + K * y;

    /* 四元数归一化 */
    qn = inv_sqrt(xu(0) * xu(0) + xu(1) * xu(1) + xu(2) * xu(2) + xu(3) * xu(3));
    xu(0) *= qn;  xu(1) *= qn;  xu(2) *= qn;  xu(3) *= qn;

    /* Joseph形式协方差更新 */
    Matrix<float, 7, 7> I7 = Matrix<float, 7, 7>::Identity();
    Matrix<float, 7, 7> IKH = I7 - K * H;
    P = IKH * Pp * IKH.transpose() + K * R * K.transpose();

    /*--- 存储并输出 ---*/
    x = xu;
    *q_0 = x(0);  *q_1 = x(1);  *q_2 = x(2);  *q_3 = x(3);

    /*======================================================================
     *  ★ 调试输出 (每100步打印一次自适应状态, 调好后可删除)
     *======================================================================*/
    //if (step_cnt % 100 == 0)
    //{
    //    printf("[EKF-Adapt] s_a=%.4f s_m=%.4f qSc=%.2f NIS_ema=%.2f a_err=%.3f m_err=%.3f\r\n",
    //        sigma_a, sigma_m, q_scale, nis_ema, a_err, m_err);
    //}
}


/*======================================================================
 *  四元数 → 欧拉角 (ZYX内旋)
 *
 *  R_b2n = Rz(ψ)·Ry(θ)·Rx(φ) 中提取:
 *    roll  = atan2( 2(q_0q_1+q_2q_3),  q_0²−q_1²−q_2²+q_3² )
 *    pitch = asin ( 2(q_0q_2−q_1q_3) )
 *    yaw   = atan2( 2(q_0q_3+q_1q_2),  q_0²+q_1²−q_2²−q_3² )
 *
 *  yaw 是数学角 (逆时针为正, 从北向西)
 *  航向角 heading = −yaw (顺时针为正, 0°=北, 90°=东)
 *--------------------------------------------------------------------*/
static void QuaternionToEuler(float q_0, float q_1, float q_2, float q_3, float* roll, float* pitch, float* yaw)
{
    float sinp = 2.0f * (q_0 * q_2 - q_1 * q_3);
    if (sinp > 1.0f) sinp = 1.0f;
    if (sinp < -1.0f) sinp = -1.0f;

    *roll = atan2f(2.0f * (q_0 * q_1 + q_2 * q_3),
        q_0 * q_0 - q_1 * q_1
        - q_2 * q_2 + q_3 * q_3);

    *pitch = asinf(sinp);

    *yaw = atan2f(2.0f * (q_0 * q_3 + q_1 * q_2),
        q_0 * q_0 + q_1 * q_1
        - q_2 * q_2 - q_3 * q_3);
}

/*======================================================================*/

void main(void)
{   
    //算法选择
    int filter_type = 0;
    /*---------- Mahony 可调参数 ----------*/
    float Kp = 2.0f;
    float Ki = 0.002f;
    float KpMag = 1.8f;
    /*---------- Madgwick 可调参数 ----------*/
    float beta = 0.2f;

    float accel[3], gyro[3], mag[3];
    float raw_accel[3], true_q[4];
    float Angle[3];
    float roll, pitch, yaw;
    ULONGLONG prevTime, currTime;
    float dt;
    int   printCnt = 0;

    // ========== 数据记录 ==========
    FILE* fp = fopen("attitude_data.csv", "w");
    if (fp == NULL) {
        printf("Error: Cannot open data file for writing!\n");
        return;
    }
    // 写入表头（23列，最后3列为均方误差）
    fprintf(fp, "Row,Time(s),AccelX(g),AccelY(g),AccelZ(g),GyroX(dps),GyroY(dps),GyroZ(dps),MagX(uT),MagY(uT),MagZ(uT),TrueRoll(deg),TruePitch(deg),TrueYaw(deg),EstRoll(deg),EstPitch(deg),EstYaw(deg),ErrRoll(deg),ErrPitch(deg),ErrYaw(deg),MSERoll(deg2),MSEPitch(deg2),MSEYaw(deg2)\n");

    ULONGLONG startTime = GetTickCount64();
    unsigned int rowIndex = 0;                // 行号

    // 累计平方误差
    double cum_err_roll2 = 0.0;
    double cum_err_pitch2 = 0.0;
    double cum_err_yaw2 = 0.0;

    OpenCOMDevice(iComPort, iBaud);
    WitInit(WIT_PROTOCOL_NORMAL, 0x50);
    WitSerialWriteRegister(SensorUartSend);
    WitRegisterCallBack(CopeSensorData);
    AutoScanSensor();

    /*==========================================================
     *  角度初始化
     *==========================================================*/
    {
        float ax_s = 0, ay_s = 0, az_s = 0;
        float mx_s = 0, my_s = 0, mz_s = 0;
        int   cnt = 0;
        float init_roll, init_pitch, init_yaw;
        
        printf("Initializing orientation (accel+mag)...\r\n");

        for (int i = 0; i < INIT_SAMPLES; i++)
        {
            Sleep(INIT_DELAY_MS);

            float a[3], m[3];
            a[0] = (float)sReg[AX] / 32768.0f * 16.0f;
            a[1] = (float)sReg[AX + 1] / 32768.0f * 16.0f;
            a[2] = (float)sReg[AX + 2] / 32768.0f * 16.0f;
            m[0] = (float)sReg[HX] / 32768.0f * 400.0f;
            m[1] = (float)sReg[HX + 1] / 32768.0f * 400.0f;
            m[2] = (float)sReg[HX + 2] / 32768.0f * 400.0f;

            float an = sqrtf(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
            float mn = sqrtf(m[0] * m[0] + m[1] * m[1] + m[2] * m[2]);
            if (an > 0.5f && an < 2.0f && mn > 10.0f)
            {
                ax_s += a[0];  ay_s += a[1];  az_s += a[2];
                mx_s += m[0];  my_s += m[1];  mz_s += m[2];
                cnt++;
            }
        }

        if (cnt > 10)
        {
            ax_s /= cnt;  ay_s /= cnt;  az_s /= cnt;
            mx_s /= cnt;  my_s /= cnt;  mz_s /= cnt;

            QuaternionInitFromAccelMag(ax_s, ay_s, az_s, mx_s, my_s, mz_s, &q_0, &q_1, &q_2, &q_3);
            QuaternionToEuler(q_0, q_1, q_2, q_3, &init_roll, &init_pitch, &init_yaw);

            printf("  Accel avg:  [%7.3f, %7.3f, %7.3f] g\r\n", ax_s, ay_s, az_s);
            printf("  Mag avg:    [%7.1f, %7.1f, %7.1f] uT\r\n", mx_s, my_s, mz_s);
            printf("  Init Euler: roll=%7.2f  pitch=%7.2f  yaw=%7.2f (deg)\r\n",
                (double)init_roll * RAD_TO_DEG,
                (double)init_pitch * RAD_TO_DEG,
                (double)init_yaw * RAD_TO_DEG);
            printf("  Init Quat:  [%.4f, %.4f, %.4f, %.4f]\r\n\r\n", q_0, q_1, q_2, q_3);
        }
        else
        {
            printf("  Warning: only %d valid samples, using q=[1,0,0,0]\r\n\r\n", cnt);
        }
    }

    prevTime = GetTickCount64();
    g_lastDataTime = GetTickCount64();

    while (1)
    {
        Sleep(10);

        /*--- 计算实际dt ---*/
        currTime = GetTickCount64();
        dt = (float)(currTime - prevTime) / 1000.0f;
        dt = 0.01f;
        prevTime = currTime;
        if (dt <= 0.0f || dt > 0.5f) dt = 0.01f;

        /*--- 读取传感器数据 ---*/
        for (int i = 0; i < 3; i++)
        {
            raw_accel[i] = (float)sReg[AX + i] / 32768.0f * 16.0f;
            gyro[i] = (float)sReg[GX + i] / 32768.0f * 2000.0f;
            mag[i] = (float)sReg[HX + i] / 32768.0f * 400.0f + mag_offset[i];
            Angle[i] = (float)sReg[Roll + i] / 32768.0f * 180.0f;
        }
        for (int i = 0; i < 4; i++)
        {
            true_q[i] = (float)sReg[q0 + i];
        }
        float true_qn = inv_sqrt(true_q[0] * true_q[0] + true_q[1] * true_q[1] + true_q[2] * true_q[2] + true_q[3] * true_q[3]);
        true_q[0] *= true_qn;  true_q[1] *= true_qn;  true_q[2] *= true_qn;  true_q[3] *= true_qn;
        ///*--- 加速度计: 低通滤波 ---*/ 不过他IMU里面已经自带了滤波，只是不知道是啥滤波算法
        {
            float rc = 1.0f / (2.0f * 3.14159265f * LPF_ACCEL_FC);
            float alpha = dt / (rc + dt);

            if (!lp_accel_init) {
                for (int i = 0; i < 3; i++) lp_accel[i] = raw_accel[i];
                lp_accel_init = 1;
            }
            for (int i = 0; i < 3; i++)
                lp_accel[i] = alpha * raw_accel[i] + (1.0f - alpha) * lp_accel[i];

            memcpy(accel, lp_accel, sizeof(accel));
        }


        if (s_cDataUpdate == 1)
        {
            s_cDataUpdate = 0;
            g_lastDataTime = GetTickCount64();
        }
        else if (GetTickCount64() - g_lastDataTime > DATA_TIMEOUT_MS)
        {
            printf("\r\n!!! Serial data timeout (>%d ms), stopping...\r\n", DATA_TIMEOUT_MS);
            break;
        }
        if (filter_type == 0) {
            ///*--- Mahony 9轴更新 ---*/比Madgwick强一些
            MahonyAHRSupdate9DOF(gyro[0], gyro[1], gyro[2],
                accel[0], accel[1], accel[2],
                mag[0], mag[1], mag[2], dt,
                Kp, Ki, KpMag,       
                &ix, &iy, &iz,      
                &q_0, &q_1, &q_2, &q_3);
        }
        else if (filter_type == 1) {
            /*--- Madgwick 9轴更新 ---不太行，静态时也抖的厉害，还没有Mahony稳*/ 
            MadgwickAHRSupdate9DOF(gyro[0], gyro[1], gyro[2],
            accel[0], accel[1], accel[2],
            mag[0], mag[1], mag[2],
            dt, beta,
            &q_0, &q_1, &q_2, &q_3);

        }
        else if (filter_type == 2) {
            /*--- EKF 9轴更新 ---*/ //还需要调参试试看
            AEKF_AHRSupdate9DOF(gyro[0], gyro[1], gyro[2],
                accel[0], accel[1], accel[2],
                mag[0], mag[1], mag[2],
                dt,
                &q_0, &q_1, &q_2, &q_3);
        }

        else if (filter_type == 3) {
            /*--- AEKF 9轴更新 ---*/
            EKF_AHRSupdate9DOF(gyro[0], gyro[1], gyro[2],
                accel[0], accel[1], accel[2],
                mag[0], mag[1], mag[2],
                dt,
                &q_0, &q_1, &q_2, &q_3);
        }
     
        
      

        /*--- 四元数 → 欧拉角 ---*/
        QuaternionToEuler(q_0, q_1, q_2, q_3, &roll, &pitch, &yaw);

        /*--- 相对时间 ---*/
        float t = (GetTickCount64() - startTime) / 1000.0f;

        /*--- 估计角度与误差 ---*/
        double est_roll = (double)roll * RAD_TO_DEG;
        double est_pitch = (double)pitch * RAD_TO_DEG;
        double est_yaw = (double)yaw * RAD_TO_DEG;

        double err_roll = Angle[0] - est_roll;
        double err_pitch = Angle[1] - est_pitch;
        double err_yaw = Angle[2] - est_yaw;

        // 累积平方误差
        cum_err_roll2 += err_roll * err_roll;
        cum_err_pitch2 += err_pitch * err_pitch;
        cum_err_yaw2 += err_yaw * err_yaw;

        /*--- 写入 CSV（23列） ---*/
        rowIndex++;
        // 计算当前均方误差 (MSE = 累计平方和 / 样本数)
        double mse_roll = cum_err_roll2 / rowIndex;
        double mse_pitch = cum_err_pitch2 / rowIndex;
        double mse_yaw = cum_err_yaw2 / rowIndex;

        fprintf(fp, "%u,%.3f,%f,%f,%f,%f,%f,%f,%f,%f,%f,%f,%f,%f,%f,%f,%f,%f,%f,%f,%.6f,%.6f,%.6f\n",
            rowIndex,                      // 1. 行号
            t,                             // 2. 时间
            accel[0], accel[1], accel[2],  // 3‑5 加速度
            gyro[0], gyro[1], gyro[2],     // 6‑8 陀螺仪
            mag[0], mag[1], mag[2],        // 9‑11 磁力计
            Angle[0], Angle[1], Angle[2],  // 12‑14 真值
            est_roll, est_pitch, est_yaw,  // 15‑17 估计值
            err_roll, err_pitch, err_yaw,  // 18‑20 瞬时误差
            mse_roll, mse_pitch, mse_yaw); // 21‑23 均方误差
        fflush(fp);

        /*--- 限速打印 (~10Hz) ---*/
        if (++printCnt >= 10)
        {
            printCnt = 0;
            printf("=============IMU输出=====================\r\n");
            printf("加速度:   %8.3f %8.3f %8.3f  (g)\r\n", accel[0], accel[1], accel[2]);
            printf("角速度:   %8.3f %8.3f %8.3f  (deg/s)\r\n", gyro[0], gyro[1], gyro[2]);
            printf("磁力计:   %8.1f %8.1f %8.1f  (uT)\r\n", mag[0], mag[1], mag[2]);
            printf("================欧拉角===================\r\n");
            printf("True : roll=%8.2f  pitch=%8.2f  yaw=%8.2f (deg)\r\n", Angle[0], Angle[1], Angle[2]);
            printf("Estimate : roll=%8.2f  pitch=%8.2f  yaw=%8.2f (deg)\r\n",est_roll, est_pitch, est_yaw);
            printf("================四元数===================\r\n");
            printf("True_q: q0=%8.4f  q1=%8.4f  q2=%8.4f q3=%8.4f\r\n", true_q[0], true_q[1], true_q[2], true_q[3]);
            printf("Estimate_q: q0=%8.4f  q1=%8.4f  q2=%8.4f q3=%8.4f\r\n", q_0, q_1, q_2, q_3);
            printf("=========================================\r\n");
        }
    }

    fclose(fp);
    printf("Data saved to attitude_data.csv\n");
}