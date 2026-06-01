//项目自带库
#include "string.h"
#include "Math.h"
#include "windows.h"
#include "Com.h"
#include <stdio.h>
#include <conio.h>
#include <math.h>
#include "wit_c_sdk.h"

//imu串口数据接收库 将主程序原来包含的函数移动到sensor_interface里了
#include "sensor_interface.h"


/*======================================================================
 *  Mahony AHRS 6轴算法 (无磁力计)
 *
 *  导航系:  东北天 (ENU)      X=East, Y=North, Z=Up
 *  机体系:  右前上 (RFU)      X=Right, Y=Forward, Z=Up
 *  旋转:    ZYX 内旋          yaw(绕Z) → pitch(绕Y) → roll(绕X)
 *  四元数:  q_0=w, q_1=x, q_2=y, q_3=z
 *  欧拉角:  roll=绕X, pitch=绕Y, yaw=绕Z
 *
 *  注意: 6轴无磁力计时, yaw会随时间漂移(加速度计只能修正roll和pitch)
 *======================================================================*/

#define DEG_TO_RAD  0.017453292519943295769236907684886f
#define RAD_TO_DEG  57.295779513082320876798154814105f
#define M_PI 3.14159265358979323846
 /*------------- Mahony 可调参数 -------------*/
 /*  Kp: 比例增益 — 越大越信任加速度计(收敛快,但抗振动差)
  *  Ki: 积分增益 — 修正陀螺仪零偏(通常设很小或为0)           */
#define Kp     2.5f
#define Ki     0.002f

  /*---------- 超时检测 ----------*/
#define DATA_TIMEOUT_MS  300   // 超时时间ms
ULONGLONG g_lastDataTime = 0;

/*------------- 四元数状态 -------------*/
static float q_0 = 1.0f, q_1 = 0.0f, q_2 = 0.0f, q_3 = 0.0f;

/*------------- 积分误差反馈 -------------*/
static float exInt = 0.0f, eyInt = 0.0f, ezInt = 0.0f;

/*------------- 快速开方倒数 (Quake III) -------------*/
static float inv_sqrt(float x)
{
    float half = 0.5f * x;
    long  i = *(long*)&x;
    i = 0x5f3759df - (i >> 1);
    x = *(float*)&i;
    x = x * (1.5f - half * x * x);
    return x;
}

/*----------------------------------------------------------------------
 *  Mahony 6轴更新
 *
 *  输入:
 *    gx, gy, gz   陀螺仪     单位 deg/s
 *    ax, ay, az   加速度计    单位 g  (内部会归一化,任意单位均可)
 *    dt           采样周期    单位 s
 *
 *  原理:
 *    1) 由当前四元数估计重力方向 v 在机体系中的投影
 *    2) 与加速度计实测方向 a 做叉积, 得到姿态误差 e
 *    3) 用 PI 控制器将误差补偿到陀螺仪角速度上
 *    4) 用修正后的角速度做四元数积分, 更新姿态
 *--------------------------------------------------------------------*/
static void MahonyAHRSupdate6DOF(float gx, float gy, float gz,
    float ax, float ay, float az,
    float dt)
{
    float norm, vx, vy, vz, ex, ey, ez;
    float q_0_, q_1_, q_2_, q_3_;

    /* 陀螺仪 deg/s → rad/s */
    gx *= DEG_TO_RAD;
    gy *= DEG_TO_RAD;
    gz *= DEG_TO_RAD;

    /*======= 加速度计修正 (数据有效时才做) =======*/
    if (!((ax == 0.0f) && (ay == 0.0f) && (az == 0.0f)))
    {
        /* 1. 归一化加速度计测量值 */
        norm = inv_sqrt(ax * ax + ay * ay + az * az);
        ax *= norm;
        ay *= norm;
        az *= norm;

        /* 2. 用当前四元数估计重力在机体系中的方向
         *    (即旋转矩阵 R_b2n 的第三行, 等价于 R_n2b 作用在 (0,0,1) 上)
         *
         *    vx = 2*(q_1*q_3 - q_0*q_2)
         *    vy = 2*(q_0*q_1 + q_2*q_3)
         *    vz = q_0^2 - q_1^2 - q_2^2 + q_3^2                        */
        vx = 2.0f * (q_1 * q_3 - q_0 * q_2);
        vy = 2.0f * (q_0 * q_1 + q_2 * q_3);
        vz = q_0 * q_0 - q_1 * q_1 - q_2 * q_2 + q_3 * q_3;

        /* 3. 叉积误差: e = a_measured × v_estimated */
        ex = ay * vz - az * vy;
        ey = az * vx - ax * vz;
        ez = ax * vy - ay * vx;

        /* 4. PI 控制器
         *    积分项累计误差, 用于补偿陀螺仪零偏 */
        exInt += Ki * ex * dt;
        eyInt += Ki * ey * dt;
        ezInt += Ki * ez * dt;

        gx += Kp * ex+ exInt;
        gy += Kp * ey+ eyInt;
        gz += Kp * ez+ ezInt;
    }

    /*======= 四元数积分: dq/dt = 0.5 * q ⊗ omega =======*/
    gx *= 0.5f * dt;
    gy *= 0.5f * dt;
    gz *= 0.5f * dt;

    q_0_ = q_0;  q_1_ = q_1;  q_2_ = q_2, q_3_ = q_3;

    q_0 += (-q_1_ * gx - q_2_ * gy - q_3 * gz);
    q_1 += (q_0_ * gx + q_2_ * gz - q_3 * gy);
    q_2 += (q_0_ * gy - q_1_ * gz + q_3 * gx);
    q_3 += (q_0_ * gz + q_1_ * gy - q_2_ * gx);

    /* 5. 归一化四元数, 防止误差累积 */
    norm = inv_sqrt(q_0 * q_0 + q_1 * q_1 + q_2 * q_2 + q_3 * q_3);
    q_0 *= norm;
    q_1 *= norm;
    q_2 *= norm;
    q_3 *= norm;
}
/*======================================================================
 *  Madgwick 6轴 AHRS (加速度计 + 陀螺仪)
 *
 *  输入: gx,gy,gz [deg/s], ax,ay,az [g], dt [s], beta [梯度下降增益]
 *  输入/输出: q_0~q_3 四元数 (w,x,y,z)
 *
 *  原理: q_dot = 0.5 * q ⊗ ω  -  β * (∇f / ||∇f||)
 *        ∇f = J_a^T * f_a
 *======================================================================*/
static void MadgwickAHRSupdate6DOF(float gx, float gy, float gz,
    float ax, float ay, float az,
    float dt, float beta,
    float* q_0, float* q_1, float* q_2, float* q_3)
{
    float recipNorm;
    float s0, s1, s2, s3;
    float qDot1, qDot2, qDot3, qDot4;
    float _2q0, _2q1, _2q2, _2q3;
    float _4q0, _4q1, _4q2, _8q1, _8q2;
    float q0q0, q0q1, q0q2, q0q3;
    float q1q1, q1q2, q1q3;
    float q2q2, q2q3;
    float q3q3;

    // 陀螺仪角度 → 弧度
    gx *= DEG_TO_RAD;
    gy *= DEG_TO_RAD;
    gz *= DEG_TO_RAD;

    // 预计算常用四元数组合
    _2q0 = 2.0f * (*q_0);
    _2q1 = 2.0f * (*q_1);
    _2q2 = 2.0f * (*q_2);
    _2q3 = 2.0f * (*q_3);
    _4q0 = 4.0f * (*q_0);
    _4q1 = 4.0f * (*q_1);
    _4q2 = 4.0f * (*q_2);
    _8q1 = 8.0f * (*q_1);
    _8q2 = 8.0f * (*q_2);
    q0q0 = (*q_0) * (*q_0);
    q0q1 = (*q_0) * (*q_1);
    q0q2 = (*q_0) * (*q_2);
    q0q3 = (*q_0) * (*q_3);
    q1q1 = (*q_1) * (*q_1);
    q1q2 = (*q_1) * (*q_2);
    q1q3 = (*q_1) * (*q_3);
    q2q2 = (*q_2) * (*q_2);
    q2q3 = (*q_2) * (*q_3);
    q3q3 = (*q_3) * (*q_3);

    // ========== 陀螺仪四元数微分 (仅陀螺仪部分) ==========
    qDot1 = 0.5f * (-(*q_1) * gx - (*q_2) * gy - (*q_3) * gz);
    qDot2 = 0.5f * ((*q_0) * gx + (*q_2) * gz - (*q_3) * gy);
    qDot3 = 0.5f * ((*q_0) * gy - (*q_1) * gz + (*q_3) * gx);
    qDot4 = 0.5f * ((*q_0) * gz + (*q_1) * gy - (*q_2) * gx);

    // ========== 加速度计修正（梯度下降） ==========
    if (!((ax == 0.0f) && (ay == 0.0f) && (az == 0.0f)))
    {
        // 归一化加速度计测量值
        recipNorm = inv_sqrt(ax * ax + ay * ay + az * az);
        ax *= recipNorm;
        ay *= recipNorm;
        az *= recipNorm;

        // 目标函数 f_a = [ 2*(q1q3 - q0q2) - ax,
        //                 2*(q0q1 + q2q3) - ay,
        //                 2*(0.5 - q1q1 - q2q2) - az ]
        float f0 = 2.0f * (q1q3 - q0q2) - ax;
        float f1 = 2.0f * (q0q1 + q2q3) - ay;
        float f2 = 2.0f * (0.5f - q1q1 - q2q2) - az;

        // 雅可比矩阵 J_a (3x4)
        float j11 = _2q2;    float j12 = -_2q3;   float j13 = _2q0;   float j14 = -_2q1;
        float j21 = -_2q1;   float j22 = _2q0;   float j23 = _2q3;   float j24 = -_2q2;
        float j31 = 0.0f;    float j32 = -_4q1;   float j33 = -_4q2;   float j34 = 0.0f;

        // 梯度 ∇f = J_a^T * f_a
        s0 = j11 * f0 + j21 * f1 + j31 * f2;
        s1 = j12 * f0 + j22 * f1 + j32 * f2;
        s2 = j13 * f0 + j23 * f1 + j33 * f2;
        s3 = j14 * f0 + j24 * f1 + j34 * f2;

        // 归一化梯度
        recipNorm = inv_sqrt(s0 * s0 + s1 * s1 + s2 * s2 + s3 * s3);
        s0 *= recipNorm;
        s1 *= recipNorm;
        s2 *= recipNorm;
        s3 *= recipNorm;

        // 修正四元数微分
        qDot1 -= beta * s0;
        qDot2 -= beta * s1;
        qDot3 -= beta * s2;
        qDot4 -= beta * s3;
    }

    // 积分
    *q_0 += qDot1 * dt;
    *q_1 += qDot2 * dt;
    *q_2 += qDot3 * dt;
    *q_3 += qDot4 * dt;

    // 归一化四元数
    recipNorm = inv_sqrt((*q_0) * (*q_0) + (*q_1) * (*q_1) +
        (*q_2) * (*q_2) + (*q_3) * (*q_3));
    *q_0 *= recipNorm;
    *q_1 *= recipNorm;
    *q_2 *= recipNorm;
    *q_3 *= recipNorm;
}
    /*======================================================================
     *  EKF_AHRSupdate6DOF — 6轴扩展卡尔曼滤波 (陀螺仪+加速度计)
     *
     *  状态: x = [qw, qx, qy, qz, bx, by, bz]  (7维)
     *  坐标系: ENU导航系, RFU机体系, ZYX内旋
     *  四元数: qw=w, qx=x, qy=y, qz=z  表示 R_b2n (体→导航)
     *
     *  预测:
     *    q̇ = ½·Ω(ω − b)·q         四元数运动学
     *    ḃ = 0                    零偏随机游走
     *
     *  观测:
     *    z = R_b2nᵀ · [0, 0, 1]   加速度计归一化值 = 重力方向在机体系投影
     *
     *  使用前请先调用一次以初始化内部状态（传入初始四元数）。
     *  每次IMU数据到来时调用本函数更新四元数。
     *======================================================================*/
    void EKF_AHRSupdate6DOF(
        float gx, float gy, float gz,      // 陀螺仪  deg/s
        float ax, float ay, float az,      // 加速度计 g (任意单位，内部归一化)
        float dt,                          // 步长 s
        float* q_0, float* q_1, float* q_2, float* q_3)  // 四元数 输入/输出
    {
        /* ------------- 内部持久状态 ------------- */
        static float x[7];                 // 状态 [qw, qx, qy, qz, bx, by, bz]
        static float P[7][7];              // 协方差矩阵 (7×7)
        static int   inited = 0;

        /* ------------- 可调噪声参数 ------------- */
        const float sigma_g = 0.01f;       // 陀螺仪角速度噪声   rad/s
        const float sigma_b = 0.0001f;     // 零偏随机游走噪声   rad/s/√s
        const float sigma_a = 0.1f;        // 加速度计量测噪声   (归一化后)

        /* ========== 首次调用：初始化状态与协方差 ========== */
        if (!inited)
        {
            x[0] = *q_0; x[1] = *q_1; x[2] = *q_2; x[3] = *q_3;
            x[4] = 0.0f;  x[5] = 0.0f;  x[6] = 0.0f;

            for (int i = 0; i < 7; i++)
                for (int j = 0; j < 7; j++)
                    P[i][j] = (i == j) ? ((i < 4) ? 0.005f : 0.01f) : 0.0f;

            inited = 1;
            return;
        }

        /* ========== 同步外部四元数 ========== */
        x[0] = *q_0; x[1] = *q_1; x[2] = *q_2; x[3] = *q_3;

        float qw = x[0], qx = x[1], qy = x[2], qz = x[3];
        float bx = x[4], by = x[5], bz = x[6];

        /* 零偏补偿后的角速度 (rad/s) */
        float wx = gx * DEG_TO_RAD - bx;
        float wy = gy * DEG_TO_RAD - by;
        float wz = gz * DEG_TO_RAD - bz;

        /* ========== 1. 状态预测 ========== */
        float dt2 = 0.5f * dt;
        float qwp = qw + dt2 * (-qx * wx - qy * wy - qz * wz);
        float qxp = qx + dt2 * (qw * wx + qy * wz - qz * wy);
        float qyp = qy + dt2 * (qw * wy - qx * wz + qz * wx);
        float qzp = qz + dt2 * (qw * wz + qx * wy - qy * wx);

        /* 四元数归一化 */
        float qn = inv_sqrt(qwp * qwp + qxp * qxp + qyp * qyp + qzp * qzp);
        qwp *= qn; qxp *= qn; qyp *= qn; qzp *= qn;

        float bx_p = bx, by_p = by, bz_p = bz;   // 零偏预测不变

        /* ========== 2. 计算状态转移雅可比 F (7×7) ========== */
        /* F = I + ∂f/∂x * dt, 这里直接使用一阶近似 */
        float F[7][7];
        for (int i = 0; i < 7; i++)
            for (int j = 0; j < 7; j++)
                F[i][j] = (i == j) ? 1.0f : 0.0f;

        // ∂q̇/∂q 部分
        F[0][1] = -0.5f * wx * dt;  F[0][2] = -0.5f * wy * dt;  F[0][3] = -0.5f * wz * dt;
        F[1][0] = 0.5f * wx * dt;  F[1][2] = 0.5f * wz * dt;  F[1][3] = -0.5f * wy * dt;
        F[2][0] = 0.5f * wy * dt;  F[2][1] = -0.5f * wz * dt;  F[2][3] = 0.5f * wx * dt;
        F[3][0] = 0.5f * wz * dt;  F[3][1] = 0.5f * wy * dt;  F[3][2] = -0.5f * wx * dt;

        // ∂q̇/∂b 部分 (零偏对四元数的影响)
        F[0][4] = 0.5f * qx * dt;  F[0][5] = 0.5f * qy * dt;  F[0][6] = 0.5f * qz * dt;
        F[1][4] = -0.5f * qw * dt;  F[1][5] = 0.5f * qz * dt;  F[1][6] = -0.5f * qy * dt;
        F[2][4] = -0.5f * qz * dt;  F[2][5] = -0.5f * qw * dt;  F[2][6] = 0.5f * qx * dt;
        F[3][4] = 0.5f * qy * dt;  F[3][5] = -0.5f * qx * dt;  F[3][6] = -0.5f * qw * dt;
        // ∂b/∂b = I (已为1)

        /* ========== 3. 过程噪声协方差 Q ========== */
        float Q[7][7];
        for (int i = 0; i < 7; i++)
            for (int j = 0; j < 7; j++)
                Q[i][j] = 0.0f;

        // 四元数部分噪声: Qq ≈ sigma_g² * (0.5*dt)² * (I - q*qᵀ)
        float a = sigma_g * sigma_g * dt2 * dt2;   // (σg * 0.5*dt)²
        Q[0][0] = a * (1.0f - qw * qw);  Q[0][1] = a * (-qw * qx);   Q[0][2] = a * (-qw * qy);   Q[0][3] = a * (-qw * qz);
        Q[1][0] = a * (-qw * qx);        Q[1][1] = a * (1.0f - qx * qx); Q[1][2] = a * (-qx * qy);   Q[1][3] = a * (-qx * qz);
        Q[2][0] = a * (-qw * qy);        Q[2][1] = a * (-qx * qy);   Q[2][2] = a * (1.0f - qy * qy); Q[2][3] = a * (-qy * qz);
        Q[3][0] = a * (-qw * qz);        Q[3][1] = a * (-qx * qz);   Q[3][2] = a * (-qy * qz);   Q[3][3] = a * (1.0f - qz * qz);

        // 零偏噪声: sigma_b² * dt
        float b = sigma_b * sigma_b * dt;
        Q[4][4] = b; Q[5][5] = b; Q[6][6] = b;

        /* ========== 4. 预测协方差 P = F * P * Fᵀ + Q ========== */
        float FP[7][7];
        for (int i = 0; i < 7; i++)
            for (int j = 0; j < 7; j++) {
                float sum = 0.0f;
                for (int k = 0; k < 7; k++) sum += F[i][k] * P[k][j];
                FP[i][j] = sum;
            }
        float Pp[7][7];
        for (int i = 0; i < 7; i++)
            for (int j = 0; j < 7; j++) {
                float sum = 0.0f;
                for (int k = 0; k < 7; k++) sum += FP[i][k] * F[j][k];   // F(j,k) = Fᵀ(k,j)
                Pp[i][j] = sum + Q[i][j];
            }

        /* ========== 5. 加速度计量测更新 ========== */
        float an2 = ax * ax + ay * ay + az * az;
        if (an2 > 0.25f)   // 加速度幅值大于0.5g时认为有效
        {
            float ai = inv_sqrt(an2);
            float axn = ax * ai, ayn = ay * ai, azn = az * ai;

            // 预测重力方向: h = R_b2nᵀ * [0,0,1]
            float hx = 2.0f * (qxp * qzp - qwp * qyp);
            float hy = 2.0f * (qwp * qxp + qyp * qzp);
            float hz = qwp * qwp - qxp * qxp - qyp * qyp + qzp * qzp;

            // 新息
            float y0 = axn - hx;
            float y1 = ayn - hy;
            float y2 = azn - hz;

            // 量测雅可比 H (3x7)
            float H[3][7] = { 0 };
            H[0][0] = -2.0f * qyp;  H[0][1] = 2.0f * qzp;  H[0][2] = -2.0f * qwp;  H[0][3] = 2.0f * qxp;
            H[1][0] = 2.0f * qxp;  H[1][1] = 2.0f * qwp;  H[1][2] = 2.0f * qzp;  H[1][3] = 2.0f * qyp;
            H[2][0] = 2.0f * qwp;  H[2][1] = -2.0f * qxp;  H[2][2] = -2.0f * qyp;  H[2][3] = 2.0f * qzp;
            // 对零偏的偏导全为0

            // 量测噪声 R (3x3)
            float R[3][3] = {
                {sigma_a * sigma_a, 0, 0},
                {0, sigma_a * sigma_a, 0},
                {0, 0, sigma_a * sigma_a}
            };

            // S = H*Pp*Hᵀ + R
            float HPp[3][7];
            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 7; j++) {
                    float sum = 0.0f;
                    for (int k = 0; k < 7; k++) sum += H[i][k] * Pp[k][j];
                    HPp[i][j] = sum;
                }
            float S[3][3];
            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 3; j++) {
                    float sum = 0.0f;
                    for (int k = 0; k < 7; k++) sum += HPp[i][k] * H[j][k];
                    S[i][j] = sum + R[i][j];
                }

            // 求解 S * Kᵀ = HPp  →  K = (S⁻¹ * HPp)ᵀ
            // 这里直接求3x3逆，解 K (7x3)
            // 求逆 (伴随矩阵法)
            float det = S[0][0] * (S[1][1] * S[2][2] - S[1][2] * S[2][1])
                - S[0][1] * (S[1][0] * S[2][2] - S[1][2] * S[2][0])
                + S[0][2] * (S[1][0] * S[2][1] - S[1][1] * S[2][0]);
            float invS[3][3];
            if (fabsf(det) > 1e-12f) {
                float invDet = 1.0f / det;
                invS[0][0] = (S[1][1] * S[2][2] - S[1][2] * S[2][1]) * invDet;
                invS[0][1] = (S[0][2] * S[2][1] - S[0][1] * S[2][2]) * invDet;
                invS[0][2] = (S[0][1] * S[1][2] - S[0][2] * S[1][1]) * invDet;
                invS[1][0] = (S[1][2] * S[2][0] - S[1][0] * S[2][2]) * invDet;
                invS[1][1] = (S[0][0] * S[2][2] - S[0][2] * S[2][0]) * invDet;
                invS[1][2] = (S[0][2] * S[1][0] - S[0][0] * S[1][2]) * invDet;
                invS[2][0] = (S[1][0] * S[2][1] - S[1][1] * S[2][0]) * invDet;
                invS[2][1] = (S[0][1] * S[2][0] - S[0][0] * S[2][1]) * invDet;
                invS[2][2] = (S[0][0] * S[1][1] - S[0][1] * S[1][0]) * invDet;
            }
            else {
                // 奇异时不用该量测
                goto SKIP_UPDATE;
            }

            float K[7][3];
            for (int i = 0; i < 7; i++)
                for (int j = 0; j < 3; j++) {
                    float sum = 0.0f;
                    for (int k = 0; k < 3; k++)
                        sum += HPp[k][i] * invS[k][j];  // HPpᵀ(i,k) = HPp(k,i)
                    K[i][j] = sum;
                }

            // 状态更新: x = xp + K*y
            float qw_u = qwp + K[0][0] * y0 + K[0][1] * y1 + K[0][2] * y2;
            float qx_u = qxp + K[1][0] * y0 + K[1][1] * y1 + K[1][2] * y2;
            float qy_u = qyp + K[2][0] * y0 + K[2][1] * y1 + K[2][2] * y2;
            float qz_u = qzp + K[3][0] * y0 + K[3][1] * y1 + K[3][2] * y2;
            float bx_u = bx_p + K[4][0] * y0 + K[4][1] * y1 + K[4][2] * y2;
            float by_u = by_p + K[5][0] * y0 + K[5][1] * y1 + K[5][2] * y2;
            float bz_u = bz_p + K[6][0] * y0 + K[6][1] * y1 + K[6][2] * y2;

            // 四元数归一化
            qn = inv_sqrt(qw_u * qw_u + qx_u * qx_u + qy_u * qy_u + qz_u * qz_u);
            x[0] = qw_u * qn; x[1] = qx_u * qn; x[2] = qy_u * qn; x[3] = qz_u * qn;
            x[4] = bx_u; x[5] = by_u; x[6] = bz_u;

            // 协方差更新 (Joseph form)
            // P = (I - K*H) * Pp * (I - K*H)ᵀ + K*R*Kᵀ
            float IKH[7][7];
            for (int i = 0; i < 7; i++)
                for (int j = 0; j < 7; j++) {
                    float s = 0.0f;
                    for (int k = 0; k < 3; k++) s += K[i][k] * H[k][j];
                    IKH[i][j] = (i == j ? 1.0f : 0.0f) - s;
                }

            float IKH_Pp[7][7];
            for (int i = 0; i < 7; i++)
                for (int j = 0; j < 7; j++) {
                    float sum = 0.0f;
                    for (int k = 0; k < 7; k++) sum += IKH[i][k] * Pp[k][j];
                    IKH_Pp[i][j] = sum;
                }

            for (int i = 0; i < 7; i++)
                for (int j = 0; j < 7; j++) {
                    float sum = 0.0f;
                    for (int k = 0; k < 7; k++) sum += IKH_Pp[i][k] * IKH[j][k];
                    P[i][j] = sum;
                }

            // 加上 K*R*Kᵀ
            float KR[7][3];
            for (int i = 0; i < 7; i++)
                for (int j = 0; j < 3; j++) {
                    float sum = 0.0f;
                    for (int k = 0; k < 3; k++) sum += K[i][k] * R[k][j];
                    KR[i][j] = sum;
                }
            for (int i = 0; i < 7; i++)
                for (int j = 0; j < 7; j++) {
                    float sum = 0.0f;
                    for (int k = 0; k < 3; k++) sum += KR[i][k] * K[j][k];
                    P[i][j] += sum;
                }

            /* 输出更新后的四元数 */
            *q_0 = x[0]; *q_1 = x[1]; *q_2 = x[2]; *q_3 = x[3];
            return;
        }

    SKIP_UPDATE:
        /* 无有效加速度计数据时，仅传播状态和协方差 */
        x[0] = qwp; x[1] = qxp; x[2] = qyp; x[3] = qzp;
        x[4] = bx_p; x[5] = by_p; x[6] = bz_p;
        for (int i = 0; i < 7; i++)
            for (int j = 0; j < 7; j++)
                P[i][j] = Pp[i][j];

        *q_0 = x[0]; *q_1 = x[1]; *q_2 = x[2]; *q_3 = x[3];
    }
/*----------------------------------------------------------------------
 *  四元数 → 欧拉角  (ZYX 内旋分解)
 *
 *  由 R = Rz(yaw) * Ry(pitch) * Rx(roll) 与四元数旋转矩阵对应项求解:
 *
 *    roll  = atan2( 2(q_0*q_1 + q_2*q_3),  q_0^2 - q_1^2 - q_2^2 + q_3^2 )
 *    pitch = asin ( 2(q_0*q_2 - q_1*q_3) )
 *    yaw   = atan2( 2(q_0*q_3 + q_1*q_2),  q_0^2 + q_1^2 - q_2^2 - q_3^2 )
 *--------------------------------------------------------------------*/
static void quaternionToEuler(float* roll, float* pitch, float* yaw)
{
    *roll = atan2f(2.0f * (q_0 * q_1 + q_2 * q_3),
        q_0 * q_0 - q_1 * q_1 - q_2 * q_2 + q_3 * q_3);

    float sinp = 2.0f * (q_0 * q_2 - q_1 * q_3);
    // 限幅到 [-1, 1] 防止 asin 出错
    if (sinp > 1.0f) sinp = 1.0f;
    if (sinp < -1.0f) sinp = -1.0f;
    *pitch = asinf(sinp);
    *yaw = atan2f(2.0f * (q_0 * q_3 + q_1 * q_2),
        q_0 * q_0 + q_1 * q_1 - q_2 * q_2 - q_3 * q_3);
}

/*======================================================================*/




void main(void)
{       
    //先在sensor_interface.cpp修改波特率，串口端口
    float accel[3], gyro[3], Angle[3], h[3];
    float roll, pitch, yaw;
    DWORD prevTime, currTime;
    float dt;
    int printCnt = 0;

    OpenCOMDevice(iComPort, iBaud);
    WitInit(WIT_PROTOCOL_NORMAL, 0x50);
    WitSerialWriteRegister(SensorUartSend);
    WitRegisterCallBack(CopeSensorData);
    AutoScanSensor();

    prevTime = GetTickCount64();
    EKF_AHRSupdate6DOF(0, 0, 0, 0, 0, 1, 0.01f, &q_0, &q_1, &q_2, &q_3);
    while (1)
    {
        Sleep(10);
        currTime = GetTickCount64();
        dt = (float)(currTime - prevTime) / 1000.0f;
        prevTime = currTime;
        if (dt <= 0.0f || dt > 0.5f) dt = 0.01f;

        for (int i = 0; i < 3; i++)
        {
            accel[i] = (float)sReg[AX + i] / 32768.0f * 16.0f;
            gyro[i]  = (float)sReg[GX + i] / 32768.0f * 2000.0f;
            Angle[i] = (float)sReg[Roll + i] / 32768.0f * 180.0f;
            h[i]     = (float)sReg[HX + i] / 32768.0f * 400.0f;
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
        //MahonyAHRSupdate6DOF(gyro[0], gyro[1], gyro[2],accel[0], accel[1], accel[2], dt);
        //MadgwickAHRSupdate6DOF(gyro[0], gyro[1], gyro[2],accel[0], accel[1], accel[2], dt,0.01, &q_0, &q_1, &q_2, &q_3);
        EKF_AHRSupdate6DOF(gyro[0], gyro[1], gyro[2],
            accel[0], accel[1], accel[2],
            dt, &q_0, &q_1, &q_2, &q_3);
        quaternionToEuler(&roll, &pitch, &yaw);   // 使用原来的转换函数

        if (++printCnt >= 10)
        {
            printCnt = 0;
            printf("a:   %8.3f %8.3f %8.3f  (g)\r\n", accel[0], accel[1], accel[2]);
            printf("w:   %8.3f %8.3f %8.3f  (deg/s)\r\n", gyro[0], gyro[1], gyro[2]);
            printf("Angle(Ture value): roll=%8.3f  pitch=%8.3f  yaw=%8.3f  (deg)\r\n", Angle[0], Angle[1], Angle[2]);
            printf("Angle(Esti value): roll=%8.3f  pitch=%8.3f  yaw=%8.3f  (deg)\r\n",
                   roll * RAD_TO_DEG, pitch * RAD_TO_DEG, yaw * RAD_TO_DEG);
        }
    }
}



