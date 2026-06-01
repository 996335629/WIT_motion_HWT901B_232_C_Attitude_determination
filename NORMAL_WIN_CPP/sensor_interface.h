#ifndef SENSOR_INTERFACE_H
#define SENSOR_INTERFACE_H

#include "windows.h"
#include "Com.h"
#include "wit_c_sdk.h"

// 全局变量声明（extern 表示在其他地方定义）
extern char s_cDataUpdate;
extern int iComPort;
extern int iBaud;
extern int iAddress;

// 函数声明
void ComRxCallBack(char* p_data, UINT32 uiSize);
void AutoScanSensor(void);
void SensorUartSend(uint8_t* p_data, uint32_t uiSize);
void CopeSensorData(uint32_t uiReg, uint32_t uiRegNum);
void DelayMs(uint16_t ms);

#endif