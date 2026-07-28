/******************************
 * Author: gymcontento herry996341591@gmail.com
 * Date: 2026-05-21 11:33:57
 * LastEditors: gymcontento herry996341591@gmail.com
 * LastEditTime: 2026-05-28 19:21:04
 * FilePath: \STAPpp\src\cpp\OuputToVTK.cpp
 * Description: 
 * 
 * Copyright (c) 2026 by ${git_name_email}, All Rights Reserved. 
 ******************************/
#include "OutputToVTK.h"
#include "Domain.h"

OutputToVTK* OutputToVTK::_instance = nullptr;

OutputToVTK::OutputToVTK(string FileName) : m_baseFilename(FileName)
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
    unsigned int totalCellSize = 0;
    
    for (unsigned int EleGrpIndex = 0; EleGrpIndex < NUMEG; EleGrpIndex++)
    {
        CElementGroup& EleGrp = FEMData->GetEleGrpList()[EleGrpIndex];
        totalElements += EleGrp.GetNUME();
        ElementTypes ElementType = EleGrp.GetElementType();
        unsigned int NUME = EleGrp.GetNUME();
        
        switch (ElementType)
        {
            case ElementTypes::T3:
                totalCellSize += NUME * 4;  // 每个T3: 3个节点 + 1个数量
                break;
            case ElementTypes::H8:
                totalCellSize += NUME * 9;  // 每个H8: 8个节点 + 1个数量
                break;
            default:
                cerr << "*** Error *** Element type " << ElementType << " has not been implemented.\n\n"; 
        }
    }

    *this << "CELLS " << totalElements << " " << totalCellSize << endl;
    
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
            case ElementTypes::H8:
                for (unsigned int Ele = 0; Ele < NUME; Ele++)
                {
                    CElement& Element = EleGrp[Ele];
                    *this << "8 " 
                          << Element.GetNodes()[0]->NodeNumber - 1 << " " 
                          << Element.GetNodes()[1]->NodeNumber - 1 << " " 
                          << Element.GetNodes()[2]->NodeNumber - 1 << " " 
                          << Element.GetNodes()[3]->NodeNumber - 1 << " " 
                          << Element.GetNodes()[4]->NodeNumber - 1 << " " 
                          << Element.GetNodes()[5]->NodeNumber - 1 << " " 
                          << Element.GetNodes()[6]->NodeNumber - 1 << " " 
                          << Element.GetNodes()[7]->NodeNumber - 1 << endl;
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
            case ElementTypes::H8:
                for (unsigned int Ele = 0; Ele < NUME; Ele++)
                    *this << "12" << endl; // VTK_HEXAHEDRON
                break;
            // 添加其他单元类型...
            default: // Invalid element type
            cerr << "*** Error *** Element type " << ElementType
                 << " has not been implemented.\n\n"; 
        }
    }
    
    // ========== 4. 节点数据（位移向量）==========
    *this << "POINT_DATA " << NUMNP << endl;
    *this << "VECTORS Displacement double" << endl;
    for (unsigned int np = 0; np < NUMNP; np++)
    {
        //首先判断这些节点的bcode是否为0，若为0，直接输出0就行，如果不为0，再调用Displacement进行输出
        CNode& Node = FEMData->GetNodeList()[np];
        // 循环节点自由度，判断bcode是否为0
        // 应该修改为您在上一个问题中的修补版本：
        for (unsigned int j = 0; j < 3; j++) // 强制只输出前3个自由度
        {
            if (j < Node.NDF && Node.bcode[j] != 0.0)
                *this << Displacement[Node.bcode[j] - 1] << " ";
            else
                *this << "0.0 ";
        }
        *this << endl;
    }

    // ========== 5. 单元数据（应力）==========
    *this << "CELL_DATA " << totalElements << endl;
    
    // ---------------- SXX ----------------
    *this << "SCALARS SXX double 1\nLOOKUP_TABLE default" << endl;
    for (unsigned int EleGrpIndex = 0; EleGrpIndex < NUMEG; EleGrpIndex++)
    {
        CElementGroup& EleGrp = FEMData->GetEleGrpList()[EleGrpIndex];
        ElementTypes ElementType = EleGrp.GetElementType();
        unsigned int NUME = EleGrp.GetNUME();
        
        if (EleGrp.GetElementType() == ElementTypes::T3) 
        {
            double s[3];
            for (unsigned int e = 0; e < NUME; e++) 
            {
                static_cast<CT3&>(EleGrp[e]).ElementStress(s, Displacement);
                *this << s[0] << endl; 
            }
        } else if (EleGrp.GetElementType() == ElementTypes::H8) 
        {
            double s[48];
            for (unsigned int e = 0; e < NUME; e++) 
            {
                static_cast<CH8&>(EleGrp[e]).ElementStress(s, Displacement);
                double avg = 0; for(int j=0; j<8; j++) avg += s[6*j + 0];
                *this << avg / 8.0 << endl; 
            }
        }
    }

    // ---------------- SYY ----------------
    *this << "SCALARS SYY double 1\nLOOKUP_TABLE default" << endl;
    for (unsigned int EleGrpIndex = 0; EleGrpIndex < NUMEG; EleGrpIndex++)
    {
        CElementGroup& EleGrp = FEMData->GetEleGrpList()[EleGrpIndex];
        ElementTypes ElementType = EleGrp.GetElementType();
        unsigned int NUME = EleGrp.GetNUME();
        
        if (EleGrp.GetElementType() == ElementTypes::T3) {
            double s[3];
            for (unsigned int e = 0; e < NUME; e++) {
                static_cast<CT3&>(EleGrp[e]).ElementStress(s, Displacement);
                *this << s[1] << endl; 
            }
        } else if (EleGrp.GetElementType() == ElementTypes::H8) {
            double s[48];
            for (unsigned int e = 0; e < NUME; e++) {
                static_cast<CH8&>(EleGrp[e]).ElementStress(s, Displacement);
                double avg = 0; for(int j=0; j<8; j++) avg += s[6*j + 1];
                *this << avg / 8.0 << endl; 
            }
        }
    }

    // ---------------- SZZ ----------------
    *this << "SCALARS SZZ double 1\nLOOKUP_TABLE default" << endl;
    for (unsigned int i = 0; i < NUMEG; i++) 
    {
        CElementGroup& EleGrp = FEMData->GetEleGrpList()[i];
        unsigned int NUME = EleGrp.GetNUME();
        if (EleGrp.GetElementType() == ElementTypes::T3) 
        {
            for (unsigned int e = 0; e < NUME; e++) *this << 0.0 << endl; // 2D element
        } else if (EleGrp.GetElementType() == ElementTypes::H8) 
        {
            double s[48];
            for (unsigned int e = 0; e < NUME; e++) 
            {
                static_cast<CH8&>(EleGrp[e]).ElementStress(s, Displacement);
                double avg = 0; for(int j=0; j<8; j++) avg += s[6*j + 2];
                *this << avg / 8.0 << endl; 
            }
        }
    }

    // ---------------- SXY ----------------
    *this << "SCALARS SXY double 1\nLOOKUP_TABLE default" << endl;
    for (unsigned int EleGrpIndex = 0; EleGrpIndex < NUMEG; EleGrpIndex++)
    {
        CElementGroup& EleGrp = FEMData->GetEleGrpList()[EleGrpIndex];
        ElementTypes ElementType = EleGrp.GetElementType();
        unsigned int NUME = EleGrp.GetNUME();
        
        if (EleGrp.GetElementType() == ElementTypes::T3) 
        {
            double s[3];
            for (unsigned int e = 0; e < NUME; e++) 
            {
                static_cast<CT3&>(EleGrp[e]).ElementStress(s, Displacement);
                *this << s[2] << endl; 
            }
        } else if (EleGrp.GetElementType() == ElementTypes::H8) 
        {
            double s[48];
            for (unsigned int e = 0; e < NUME; e++) 
            {
                static_cast<CH8&>(EleGrp[e]).ElementStress(s, Displacement);
                double avg = 0; for(int j=0; j<8; j++) avg += s[6*j + 3];
                *this << avg / 8.0 << endl; 
            }
        }
    }

    // ---------------- SYZ ----------------
    *this << "SCALARS SYZ double 1\nLOOKUP_TABLE default" << endl;
    for (unsigned int i = 0; i < NUMEG; i++) 
    {
        CElementGroup& EleGrp = FEMData->GetEleGrpList()[i];
        unsigned int NUME = EleGrp.GetNUME();
        if (EleGrp.GetElementType() == ElementTypes::T3) 
        {
            for (unsigned int e = 0; e < NUME; e++) *this << 0.0 << endl;
        } else if (EleGrp.GetElementType() == ElementTypes::H8) 
        {
            double s[48];
            for (unsigned int e = 0; e < NUME; e++) 
            {
                static_cast<CH8&>(EleGrp[e]).ElementStress(s, Displacement);
                double avg = 0; for(int j=0; j<8; j++) avg += s[6*j + 4];
                *this << avg / 8.0 << endl; 
            }
        }
    }

    // ---------------- SXZ ----------------
    *this << "SCALARS SXZ double 1\nLOOKUP_TABLE default" << endl;
    for (unsigned int i = 0; i < NUMEG; i++) 
    {
        CElementGroup& EleGrp = FEMData->GetEleGrpList()[i];
        unsigned int NUME = EleGrp.GetNUME();
        if (EleGrp.GetElementType() == ElementTypes::T3) 
        {
            for (unsigned int e = 0; e < NUME; e++) *this << 0.0 << endl;
        } else if (EleGrp.GetElementType() == ElementTypes::H8) 
        {
            double s[48];
            for (unsigned int e = 0; e < NUME; e++) 
            {
                static_cast<CH8&>(EleGrp[e]).ElementStress(s, Displacement);
                double avg = 0; for(int j=0; j<8; j++) avg += s[6*j + 5];
                *this << avg / 8.0 << endl; 
            }
        }
    }

// ------------- von Mises -------------
    *this << "SCALARS vonMises double 1\nLOOKUP_TABLE default" << endl;
    for (unsigned int i = 0; i < NUMEG; i++) 
    {
        CElementGroup& EleGrp = FEMData->GetEleGrpList()[i];
        unsigned int NUME = EleGrp.GetNUME();
        if (EleGrp.GetElementType() == ElementTypes::T3) 
        {
            double s[3];
            for (unsigned int e = 0; e < NUME; e++) 
            {
                static_cast<CT3&>(EleGrp[e]).ElementStress(s, Displacement);
                double sx = s[0], sy = s[1], sxy = s[2];
                *this << sqrt(sx*sx + sy*sy - sx*sy + 3*sxy*sxy) << endl;
            }
        } else if (EleGrp.GetElementType() == ElementTypes::H8) 
        {
            double s[48];
            for (unsigned int e = 0; e < NUME; e++) 
            {
                static_cast<CH8&>(EleGrp[e]).ElementStress(s, Displacement);
                double sx = 0, sy = 0, sz = 0, sxy = 0, syz = 0, sxz = 0;
                for(int j=0; j<8; j++) 
                {
                    sx += s[6*j + 0]; sy += s[6*j + 1]; sz += s[6*j + 2];
                    sxy += s[6*j + 3]; syz += s[6*j + 4]; sxz += s[6*j + 5];
                }
                sx /= 8.0; sy /= 8.0; sz /= 8.0; 
                sxy /= 8.0; syz /= 8.0; sxz /= 8.0;
                
                double vonMises = sqrt(0.5 * ((sx-sy)*(sx-sy) + (sy-sz)*(sy-sz) + (sz-sx)*(sz-sx) + 6*(sxy*sxy + syz*syz + sxz*sxz)));
                *this << vonMises << endl;
            }
        }
    }
}

void OutputToVTK::OutputStepVTK(unsigned int step)
{
    CDomain* FEMData = CDomain::GetInstance();

    double* Displacement = FEMData->GetDisplacement();

    const unsigned int NUMNP = FEMData->GetNUMNP();
    const unsigned int NUMEG = FEMData->GetNUMEG();

    // ========== 构造步文件名 ==========
    string basename = m_baseFilename;
    // 去掉 .vtk 后缀
    size_t dot_pos = basename.rfind('.');
    if (dot_pos != string::npos)
        basename = basename.substr(0, dot_pos);

    // 格式: basename_stepNNN.vtk
    char stepstr[32];
    snprintf(stepstr, sizeof(stepstr), "_step%03u.vtk", step);
    string stepFilename = basename + stepstr;

    // ========== 打开步文件 ==========
    ofstream stepFile(stepFilename);
    if (!stepFile)
    {
        cerr << "*** Error *** Cannot open VTK file: " << stepFilename << endl;
        exit(3);
    }

    // ========== VTK 文件头 ==========
    stepFile << "# vtk DataFile Version 3.0" << endl;
    stepFile << "FEM Results - Step " << step << endl;
    stepFile << "ASCII" << endl;
    stepFile << "DATASET UNSTRUCTURED_GRID" << endl;

    // ========== 1. POINTS ==========
    stepFile << "POINTS " << NUMNP << " double" << endl;
    for (unsigned int np = 0; np < NUMNP; np++)
    {
        CNode& Node = FEMData->GetNodeList()[np];
        stepFile << Node.XYZ[0] << " " << Node.XYZ[1] << " " << Node.XYZ[2] << endl;
    }

    // ========== 2. CELLS (统计) ==========
    unsigned int totalElements = 0;
    unsigned int totalCellSize = 0;

    for (unsigned int Eg = 0; Eg < NUMEG; Eg++)
    {
        CElementGroup& EleGrp = FEMData->GetEleGrpList()[Eg];
        unsigned int NUME = EleGrp.GetNUME();
        totalElements += NUME;
        ElementTypes etype = EleGrp.GetElementType();

        switch (etype)
        {
        case ElementTypes::T3:
            totalCellSize += NUME * 4;
            break;
        case ElementTypes::H8:
            totalCellSize += NUME * 9;
            break;
        default:
            cerr << "*** Warning *** Element type not supported in VTK output." << endl;
        }
    }

    stepFile << "CELLS " << totalElements << " " << totalCellSize << endl;

    for (unsigned int Eg = 0; Eg < NUMEG; Eg++)
    {
        CElementGroup& EleGrp = FEMData->GetEleGrpList()[Eg];
        ElementTypes etype = EleGrp.GetElementType();
        unsigned int NUME = EleGrp.GetNUME();

        switch (etype)
        {
        case ElementTypes::T3:
            for (unsigned int e = 0; e < NUME; e++)
            {
                CElement& elem = EleGrp[e];
                stepFile << "3 "
                         << elem.GetNodes()[0]->NodeNumber - 1 << " "
                         << elem.GetNodes()[1]->NodeNumber - 1 << " "
                         << elem.GetNodes()[2]->NodeNumber - 1 << endl;
            }
            break;
        case ElementTypes::H8:
            for (unsigned int e = 0; e < NUME; e++)
            {
                CElement& elem = EleGrp[e];
                stepFile << "8 "
                         << elem.GetNodes()[0]->NodeNumber - 1 << " "
                         << elem.GetNodes()[1]->NodeNumber - 1 << " "
                         << elem.GetNodes()[2]->NodeNumber - 1 << " "
                         << elem.GetNodes()[3]->NodeNumber - 1 << " "
                         << elem.GetNodes()[4]->NodeNumber - 1 << " "
                         << elem.GetNodes()[5]->NodeNumber - 1 << " "
                         << elem.GetNodes()[6]->NodeNumber - 1 << " "
                         << elem.GetNodes()[7]->NodeNumber - 1 << endl;
            }
            break;
        default:
            break;
        }
    }

    // ========== 3. CELL_TYPES ==========
    stepFile << "CELL_TYPES " << totalElements << endl;
    for (unsigned int Eg = 0; Eg < NUMEG; Eg++)
    {
        CElementGroup& EleGrp = FEMData->GetEleGrpList()[Eg];
        ElementTypes etype = EleGrp.GetElementType();
        unsigned int NUME = EleGrp.GetNUME();

        switch (etype)
        {
        case ElementTypes::T3:
            for (unsigned int e = 0; e < NUME; e++)
                stepFile << "5" << endl;   // VTK_TRIANGLE
            break;
        case ElementTypes::H8:
            for (unsigned int e = 0; e < NUME; e++)
                stepFile << "12" << endl;  // VTK_HEXAHEDRON
            break;
        default:
            break;
        }
    }

    // ========== 4. POINT_DATA: Displacement ==========
    stepFile << "POINT_DATA " << NUMNP << endl;
    stepFile << "VECTORS Displacement double" << endl;
    for (unsigned int np = 0; np < NUMNP; np++)
    {
        CNode& Node = FEMData->GetNodeList()[np];
        for (unsigned int j = 0; j < 3; j++)
        {
            if (j < CNode::NDF && Node.bcode[j] != 0)
                stepFile << Displacement[Node.bcode[j] - 1] << " ";
            else
                stepFile << "0.0 ";
        }
        stepFile << endl;
    }

    // ========== 5. CELL_DATA: Stress (converged plastic stress) ==========
    stepFile << "CELL_DATA " << totalElements << endl;

    // --- SXX ---
    stepFile << "SCALARS SXX double 1\nLOOKUP_TABLE default" << endl;
    for (unsigned int Eg = 0; Eg < NUMEG; Eg++)
    {
        CElementGroup& EleGrp = FEMData->GetEleGrpList()[Eg];
        ElementTypes etype = EleGrp.GetElementType();
        unsigned int NUME = EleGrp.GetNUME();

        if (etype == ElementTypes::H8)
        {
            for (unsigned int e = 0; e < NUME; e++)
            {
                double s_avg[6];
                static_cast<CH8&>(EleGrp[e]).GetAveragedConvergedStress(s_avg);
                stepFile << s_avg[0] << endl;
            }
        }
        else
        {
            double s[48];
            for (unsigned int e = 0; e < NUME; e++)
            {
                static_cast<CT3&>(EleGrp[e]).ElementStress(s, Displacement);
                stepFile << s[0] << endl;
            }
        }
    }

    // --- SYY ---
    stepFile << "SCALARS SYY double 1\nLOOKUP_TABLE default" << endl;
    for (unsigned int Eg = 0; Eg < NUMEG; Eg++)
    {
        CElementGroup& EleGrp = FEMData->GetEleGrpList()[Eg];
        ElementTypes etype = EleGrp.GetElementType();
        unsigned int NUME = EleGrp.GetNUME();

        if (etype == ElementTypes::H8)
        {
            for (unsigned int e = 0; e < NUME; e++)
            {
                double s_avg[6];
                static_cast<CH8&>(EleGrp[e]).GetAveragedConvergedStress(s_avg);
                stepFile << s_avg[1] << endl;
            }
        }
        else
        {
            double s[48];
            for (unsigned int e = 0; e < NUME; e++)
            {
                static_cast<CT3&>(EleGrp[e]).ElementStress(s, Displacement);
                stepFile << s[1] << endl;
            }
        }
    }

    // --- SZZ ---
    stepFile << "SCALARS SZZ double 1\nLOOKUP_TABLE default" << endl;
    for (unsigned int Eg = 0; Eg < NUMEG; Eg++)
    {
        CElementGroup& EleGrp = FEMData->GetEleGrpList()[Eg];
        ElementTypes etype = EleGrp.GetElementType();
        unsigned int NUME = EleGrp.GetNUME();

        if (etype == ElementTypes::H8)
        {
            for (unsigned int e = 0; e < NUME; e++)
            {
                double s_avg[6];
                static_cast<CH8&>(EleGrp[e]).GetAveragedConvergedStress(s_avg);
                stepFile << s_avg[2] << endl;
            }
        }
        else
        {
            for (unsigned int e = 0; e < NUME; e++)
                stepFile << "0.0" << endl;
        }
    }

    // --- SXY ---
    stepFile << "SCALARS SXY double 1\nLOOKUP_TABLE default" << endl;
    for (unsigned int Eg = 0; Eg < NUMEG; Eg++)
    {
        CElementGroup& EleGrp = FEMData->GetEleGrpList()[Eg];
        ElementTypes etype = EleGrp.GetElementType();
        unsigned int NUME = EleGrp.GetNUME();

        if (etype == ElementTypes::H8)
        {
            for (unsigned int e = 0; e < NUME; e++)
            {
                double s_avg[6];
                static_cast<CH8&>(EleGrp[e]).GetAveragedConvergedStress(s_avg);
                stepFile << s_avg[3] << endl;
            }
        }
        else
        {
            double s[48];
            for (unsigned int e = 0; e < NUME; e++)
            {
                static_cast<CT3&>(EleGrp[e]).ElementStress(s, Displacement);
                stepFile << s[2] << endl;
            }
        }
    }

    // --- SYZ ---
    stepFile << "SCALARS SYZ double 1\nLOOKUP_TABLE default" << endl;
    for (unsigned int Eg = 0; Eg < NUMEG; Eg++)
    {
        CElementGroup& EleGrp = FEMData->GetEleGrpList()[Eg];
        ElementTypes etype = EleGrp.GetElementType();
        unsigned int NUME = EleGrp.GetNUME();

        if (etype == ElementTypes::H8)
        {
            for (unsigned int e = 0; e < NUME; e++)
            {
                double s_avg[6];
                static_cast<CH8&>(EleGrp[e]).GetAveragedConvergedStress(s_avg);
                stepFile << s_avg[4] << endl;
            }
        }
        else
        {
            for (unsigned int e = 0; e < NUME; e++)
                stepFile << "0.0" << endl;
        }
    }

    // --- SXZ ---
    stepFile << "SCALARS SXZ double 1\nLOOKUP_TABLE default" << endl;
    for (unsigned int Eg = 0; Eg < NUMEG; Eg++)
    {
        CElementGroup& EleGrp = FEMData->GetEleGrpList()[Eg];
        ElementTypes etype = EleGrp.GetElementType();
        unsigned int NUME = EleGrp.GetNUME();

        if (etype == ElementTypes::H8)
        {
            for (unsigned int e = 0; e < NUME; e++)
            {
                double s_avg[6];
                static_cast<CH8&>(EleGrp[e]).GetAveragedConvergedStress(s_avg);
                stepFile << s_avg[5] << endl;
            }
        }
        else
        {
            for (unsigned int e = 0; e < NUME; e++)
                stepFile << "0.0" << endl;
        }
    }

    // --- vonMises (从 converged stress 计算) ---
    stepFile << "SCALARS vonMises double 1\nLOOKUP_TABLE default" << endl;
    for (unsigned int Eg = 0; Eg < NUMEG; Eg++)
    {
        CElementGroup& EleGrp = FEMData->GetEleGrpList()[Eg];
        ElementTypes etype = EleGrp.GetElementType();
        unsigned int NUME = EleGrp.GetNUME();

        if (etype == ElementTypes::H8)
        {
            for (unsigned int e = 0; e < NUME; e++)
            {
                double s_avg[6];
                static_cast<CH8&>(EleGrp[e]).GetAveragedConvergedStress(s_avg);
                double sx = s_avg[0], sy = s_avg[1], sz = s_avg[2];
                double sxy = s_avg[3], syz = s_avg[4], sxz = s_avg[5];
                double vm = sqrt(0.5 * ((sx-sy)*(sx-sy) + (sy-sz)*(sy-sz) + (sz-sx)*(sz-sx)
                                + 6.0*(sxy*sxy + syz*syz + sxz*sxz)));
                stepFile << vm << endl;
            }
        }
        else
        {
            double s[48];
            for (unsigned int e = 0; e < NUME; e++)
            {
                static_cast<CT3&>(EleGrp[e]).ElementStress(s, Displacement);
                double sx = s[0], sy = s[1], sxy = s[2];
                stepFile << sqrt(sx*sx + sy*sy - sx*sy + 3.0*sxy*sxy) << endl;
            }
        }
    }

    // --- Equivalent Plastic Strain (only for H8 with plasticity) ---
    stepFile << "SCALARS EpsP double 1\nLOOKUP_TABLE default" << endl;
    for (unsigned int Eg = 0; Eg < NUMEG; Eg++)
    {
        CElementGroup& EleGrp = FEMData->GetEleGrpList()[Eg];
        ElementTypes etype = EleGrp.GetElementType();
        unsigned int NUME = EleGrp.GetNUME();

        if (etype == ElementTypes::H8)
        {
            for (unsigned int e = 0; e < NUME; e++)
            {
                double eps_p = static_cast<CH8&>(EleGrp[e]).GetAveragedEquivalentPlasticStrain();
                stepFile << eps_p << endl;
            }
        }
        else
        {
            for (unsigned int e = 0; e < NUME; e++)
                stepFile << "0.0" << endl;
        }
    }

    stepFile.close();
}

