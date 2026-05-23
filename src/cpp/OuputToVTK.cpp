/******************************
 * Author: gymcontento herry996341591@gmail.com
 * Date: 2026-05-21 11:33:57
 * LastEditors: gymcontento herry996341591@gmail.com
 * LastEditTime: 2026-05-22 12:32:17
 * FilePath: \STAPpp\src\cpp\OuputToVTK.cpp
 * Description: 
 * 
 * Copyright (c) 2026 by ${git_name_email}, All Rights Reserved. 
 ******************************/
#include "OutputToVTK.h"
#include "Domain.h"

OutputToVTK* OutputToVTK::_instance = nullptr;

OutputToVTK::OutputToVTK(string FileName)
{
    OutputFile.open(FileName);

    if (!OutputFile)
    {
        cerr << "*** Error *** File " << FileName << " does not exist !" << endl;
        exit(3);
    }
}

OutputToVTK *OutputToVTK::Instance(string FileName)
{
    if (!_instance)
        _instance = new OutputToVTK(FileName);
    return _instance;
}

void OutputToVTK::OutputElementStress()
{
    // The amplification factor coeff
    // Output = InitPosition + coeff * Displacement
    //        = InitPosition + coeff * (FinalPosition - InitPosition);
    CDomain* FEMData = CDomain::GetInstance();

    double* Displacement = FEMData->GetDisplacement();

    const unsigned int NUMEG = FEMData->GetNUMEG(); // Number of element groups

    // ========== VTK文件头 ==========
    *this << "# vtk DataFile Version 3.0" << endl;
    *this << "FEM Results" << endl;
    *this << "ASCII" << endl;
    *this << "DATASET UNSTRUCTURED_GRID" << endl;

    unsigned int NUMNP = FEMData->GetNUMNP();
    // ========== 1. 输出所有节点坐标（只输出一次）==========
    *this << "POINTS " << NUMNP << " double" << endl;
    for (unsigned int np = 0; np <  NUMNP; np++)
    {
        CNode& Node = FEMData->GetNodeList()[np];
        *this << Node.XYZ[0] << " " << Node.XYZ[1] << " " << Node.XYZ[2] << endl;
    }

    // ========== 2. 统计所有单元并输出拓扑 ==========
    // 先计算总单元数
    unsigned int totalElements = 0;
    for (unsigned int EleGrpIndex = 0; EleGrpIndex < NUMEG; EleGrpIndex++)
    {
        CElementGroup& EleGrp = FEMData->GetEleGrpList()[EleGrpIndex];
        totalElements += EleGrp.GetNUME();
    }

    // 计算CELLS数据的总大小
    unsigned int totalCellSize = 0;
    for (unsigned int EleGrpIndex = 0; EleGrpIndex < NUMEG; EleGrpIndex++)
    {
        CElementGroup& EleGrp = FEMData->GetEleGrpList()[EleGrpIndex];
        ElementTypes ElementType = EleGrp.GetElementType();
        unsigned int NUME = EleGrp.GetNUME();
        
        switch (ElementType)
        {
            case ElementTypes::T3:
                totalCellSize += NUME * 4;  // 每个T3: 3个节点 + 1个数量
                break;
            // 添加其他单元类型...
            default: // Invalid element type
            cerr << "*** Error *** Element type " << ElementType
                 << " has not been implemented.\n\n"; 
        }
    }

    // 输出单元拓扑
    for (unsigned int EleGrpIndex = 0; EleGrpIndex < NUMEG; EleGrpIndex++)
    {

        // Get the ElementGroup and related infos
        CElementGroup& EleGrp = FEMData->GetEleGrpList()[EleGrpIndex];
        ElementTypes ElementType = EleGrp.GetElementType();	// ElementType
        unsigned int NUME = EleGrp.GetNUME();				// Number of elements
		
        switch (ElementType)
        {
            case ElementTypes::T3:
                // ========== 单元拓扑 ==========
                *this << "CELLS " << NUME << " " << NUME * 4 << endl; // 每个单元4个整数：3个节点索引 + 1个节点数量
                for (unsigned int Ele = 0; Ele < NUME; Ele++)
                {
                    CElement& Element = EleGrp[Ele];
                    *this << "3 " 
                          << Element.GetNodes()[0]->NodeNumber - 1 << " " 
                          << Element.GetNodes()[1]->NodeNumber - 1 << " " 
                          << Element.GetNodes()[2]->NodeNumber - 1 << endl;
                }
                break;
            default: // Invalid element type
            cerr << "*** Error *** Element type " << ElementType
                 << " has not been implemented.\n\n"; 
        }
    }

    // ========== 3. 输出所有单元类型 ==========
    *this << "CELL_TYPES " << totalElements << endl;
    for (unsigned int EleGrpIndex = 0; EleGrpIndex < NUMEG; EleGrpIndex++)
    {
        CElementGroup& EleGrp = FEMData->GetEleGrpList()[EleGrpIndex];
        ElementTypes ElementType = EleGrp.GetElementType();
        unsigned int NUME = EleGrp.GetNUME();
        
        switch (ElementType)
        {
            case ElementTypes::T3:
                for (unsigned int Ele = 0; Ele < NUME; Ele++)
                {
                    *this << "5" << endl;  // VTK_TRIANGLE
                }
                break;
            // 添加其他单元类型...
            default: // Invalid element type
            cerr << "*** Error *** Element type " << ElementType
                 << " has not been implemented.\n\n"; 
        }
    }
    
    // ========== 4. 节点数据（位移向量）==========
    *this << "POINT_DATA " << NUMNP << endl;
    // 位移向量（用于变形显示）
    *this << "VECTORS Displacement double" << endl;
    for (unsigned int np = 0; np < NUMNP; np++)
    {
        //首先判断这些节点的bcode是否为0，若为0，直接输出0就行，如果不为0，再调用Displacement进行输出
        CNode& Node = FEMData->GetNodeList()[np];
        // 循环节点自由度，判断bcode是否为0
        for (unsigned int j = 0; j < Node.NDF; j++)
        {
            if (Node.bcode[j] == 0.0)
            {
                *this << "0.0 ";
            }
            else
            {
                *this << Displacement[Node.bcode[j] - 1] << " ";
            }
        }
        *this << endl;
    }

    // ========== 5. 单元数据（应力）==========
    *this << "CELL_DATA " << totalElements << endl;
    
    // SXX应力
    *this << "SCALARS SXX double 1" << endl;
    *this << "LOOKUP_TABLE default" << endl;
    for (unsigned int EleGrpIndex = 0; EleGrpIndex < NUMEG; EleGrpIndex++)
    {
        CElementGroup& EleGrp = FEMData->GetEleGrpList()[EleGrpIndex];
        ElementTypes ElementType = EleGrp.GetElementType();
        unsigned int NUME = EleGrp.GetNUME();
        
        switch (ElementType)
        {
            case ElementTypes::T3:
            {
                double stressT3[3];
                for (unsigned int Ele = 0; Ele < NUME; Ele++)
                {
                    CElement& Element = EleGrp[Ele];
                    static_cast<CT3&>(Element).ElementStress(stressT3, Displacement);
                    *this << stressT3[0] << endl;  // SXX 应力
                }
                break;
            }
            // 添加其他单元类型...
        }
    }

    // SYY应力
    *this << "SCALARS SYY double 1" << endl;
    *this << "LOOKUP_TABLE default" << endl;
    for (unsigned int EleGrpIndex = 0; EleGrpIndex < NUMEG; EleGrpIndex++)
    {
        CElementGroup& EleGrp = FEMData->GetEleGrpList()[EleGrpIndex];
        ElementTypes ElementType = EleGrp.GetElementType();
        unsigned int NUME = EleGrp.GetNUME();
        
        switch (ElementType)
        {
            case ElementTypes::T3:
            {
                double stressT3[3];
                for (unsigned int Ele = 0; Ele < NUME; Ele++)
                {
                    CElement& Element = EleGrp[Ele];
                    static_cast<CT3&>(Element).ElementStress(stressT3, Displacement);
                    *this << stressT3[1] << endl;  // SYY
                }
                break;
            }
        }
    }

    // SXY应力
    *this << "SCALARS SXY double 1" << endl;
    *this << "LOOKUP_TABLE default" << endl;
    for (unsigned int EleGrpIndex = 0; EleGrpIndex < NUMEG; EleGrpIndex++)
    {
        CElementGroup& EleGrp = FEMData->GetEleGrpList()[EleGrpIndex];
        ElementTypes ElementType = EleGrp.GetElementType();
        unsigned int NUME = EleGrp.GetNUME();
        
        switch (ElementType)
        {
            case ElementTypes::T3:
            {
                double stressT3[3];
                for (unsigned int Ele = 0; Ele < NUME; Ele++)
                {
                    CElement& Element = EleGrp[Ele];
                    static_cast<CT3&>(Element).ElementStress(stressT3, Displacement);
                    *this << stressT3[2] << endl;  // SXY
                }
                break;
            }
        }
    }

    // von Mises应力
    *this << "SCALARS vonMises double 1" << endl;
    *this << "LOOKUP_TABLE default" << endl;
    for (unsigned int EleGrpIndex = 0; EleGrpIndex < NUMEG; EleGrpIndex++)
    {
        CElementGroup& EleGrp = FEMData->GetEleGrpList()[EleGrpIndex];
        ElementTypes ElementType = EleGrp.GetElementType();
        unsigned int NUME = EleGrp.GetNUME();
        
        switch (ElementType)
        {
            case ElementTypes::T3:
            {
                double stressT3[3];
                for (unsigned int Ele = 0; Ele < NUME; Ele++)
                {
                    CElement& Element = EleGrp[Ele];
                    static_cast<CT3&>(Element).ElementStress(stressT3, Displacement);
                    double sx = stressT3[0];
                    double sy = stressT3[1];
                    double sxy = stressT3[2];
                    double vonMises = sqrt(sx*sx + sy*sy - sx*sy + 3*sxy*sxy);
                    *this << vonMises << endl;
                }
                break;
            }
        }
    }
}
