#include "sensor_interface.h"

// 定义全局变量（不加 static）
char s_cDataUpdate = 0;
int iComPort = 3;    // 端口号
int iBaud = 115200;  // 波特率
int iAddress = 0x50; // 地址

void ComRxCallBack(char* p_data, UINT32 uiSize)
{
    for (UINT32 i = 0; i < uiSize; i++)
        WitSerialDataIn(p_data[i]);
}

void DelayMs(uint16_t ms) { Sleep(ms); }

void SensorUartSend(uint8_t* p_data, uint32_t uiSize)
{
    SendUARTMessageLength((const char*)p_data, uiSize);
}

void CopeSensorData(uint32_t uiReg, uint32_t uiRegNum)
{
    s_cDataUpdate = 1;
}

void AutoScanSensor(void)
{
    const uint32_t c_uiBaud[7] = { 4800, 9600, 19200, 38400, 57600, 115200, 230400 };
    int i, iRetry;

    for (i = 0; i < 7; i++)
    {
        CloseCOMDevice();
        OpenCOMDevice(iComPort, c_uiBaud[i]);
        iRetry = 2;
        do
        {
            s_cDataUpdate = 0;
            WitReadReg(AX, 3);
            Sleep(100);
            if (s_cDataUpdate != 0)
            {
                printf("%d baud find sensor\r\n\r\n", c_uiBaud[i]);
                return;
            }
            iRetry--;
        } while (iRetry);
    }
    printf("can not find sensor\r\n");
    printf("please check your connection\r\n");
}