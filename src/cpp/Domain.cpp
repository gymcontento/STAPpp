/*****************************************************************************/
/*  STAP++ : A C++ FEM code sharing the same input data file with STAP90     */
/*     Computational Dynamics Laboratory                                     */
/*     School of Aerospace Engineering, Tsinghua University                  */
/*                                                                           */
/*     Release 1.11, November 22, 2017                                       */
/*                                                                           */
/*     http://www.comdyn.cn/                                                 */
/*****************************************************************************/

#include <cmath>
#include <cfloat>
#include "Domain.h"
#include "Material.h"

using namespace std;

//	Clear an array
template <class type> void clear( type* a, unsigned int N )
{
	for (unsigned int i = 0; i < N; i++)
		a[i] = 0;
}

CDomain* CDomain::_instance = nullptr;

//	Constructor
CDomain::CDomain()
{
	Title[0] = '0';
	MODEX = 0;

	NUMNP = 0;
	NodeList = nullptr;
	
	NUMEG = 0;
	EleGrpList = nullptr;
	
	NLCASE = 0;
	NLOAD = nullptr;
	LoadCases = nullptr;
	
	NEQ = 0;

	Force = nullptr;
	StiffnessMatrix = nullptr;
}

//	Desconstructor
CDomain::~CDomain()
{
	delete [] NodeList;

	delete [] EleGrpList;

	delete [] NLOAD;
	delete [] LoadCases;

	delete [] Force;
    delete [] ForceExt;
    delete [] ForceInt;
    delete [] ResidualForce;
    delete [] DeltaU;
	delete StiffnessMatrix;
}

//	Return pointer to the instance of the Domain class
CDomain* CDomain::GetInstance()
{
	if (!_instance) 
		_instance = new CDomain();
	
	return _instance;
}

//	Read domain data from the input data file
bool CDomain::ReadData(string FileName, string OutFile)
{
	Input.open(FileName);

	if (!Input) 
	{
		cerr << "*** Error *** File " << FileName << " does not exist !" << endl;
		exit(3);
	}

	COutputter* Output = COutputter::GetInstance(OutFile);

//	Read the heading line
	Input.getline(Title, 256);
	Output->OutputHeading();

//	Read the control line
	Input >> NUMNP >> NUMEG >> NLCASE >> MODEX >> NSTEP;

//	Read nodal point data
	if (ReadNodalPoints())
        Output->OutputNodeInfo();
    else
        return false;

//	Read load data
	if (ReadLoadCases())
        Output->OutputLoadInfo();
    else
        return false;

//	Read element data
	if (ReadElements())
        Output->OutputElementInfo();
    else
        return false;

	//	Update equation number
	CalculateEquationNumber();
	Output->OutputEquationNumber();

	return true;
}

//	Read nodal point data
bool CDomain::ReadNodalPoints()
{

//	Read nodal point data lines
	NodeList = new CNode[NUMNP];

//	Loop over for all nodal points
	for (unsigned int np = 0; np < NUMNP; np++)
    {
		if (!NodeList[np].Read(Input, np))
			return false;
    }

	return true;
}

//	Calculate global equation numbers corresponding to every degree of freedom of each node
void CDomain::CalculateEquationNumber()
{
	// Adjust bcode for nodes of structure elements
	// Default values of the last 3 bcodes (related to the rotation):
	//     Structure elements: active,     value = 0;
	//     Solid elements:     not active, value = 1.
	for (unsigned int EleGrp = 0; EleGrp < NUMEG; EleGrp++)
    {
        ElementTypes eleType = EleGrpList[EleGrp].GetElementType();
        if (eleType == ElementTypes::Beam)
        {
            const unsigned int NumE = EleGrpList[EleGrp].GetNUME();
            for (unsigned int NumEle = 0; NumEle < NumE; NumEle++)
            {
                const unsigned int NEN = EleGrpList[EleGrp].GetElement(NumEle).GetNEN();
                CNode** ElementNode = EleGrpList[EleGrp].GetElement(NumEle).GetNodes();
                for (unsigned int NumNode = 0; NumNode < NEN; NumNode++)
                {
                    if (!ElementNode[NumNode]->RotationDOFManuallyInputFlag)
                    {
                        const unsigned int N = ElementNode[NumNode]->NodeNumber;
                        NodeList[N - 1].bcode[3] = 0;
                        NodeList[N - 1].bcode[4] = 0;
                        NodeList[N - 1].bcode[5] = 0;
                    }   
                }
            }
        }
		else if (eleType == ElementTypes::Shell || eleType == ElementTypes::Plate)
		{
			const unsigned int NumE = EleGrpList[EleGrp].GetNUME();
            for (unsigned int NumEle = 0; NumEle < NumE; NumEle++)
            {
                const unsigned int NEN = EleGrpList[EleGrp].GetElement(NumEle).GetNEN();
                CNode** ElementNode = EleGrpList[EleGrp].GetElement(NumEle).GetNodes();
                bool x_inpl = true; //judge if all points have the same x 
                bool y_inpl = true;
                bool z_inpl = true;
                for (unsigned int NumNode = 1; NumNode < NEN; NumNode++)
                {
                    if (x_inpl && abs(ElementNode[NumNode]->XYZ[0] - ElementNode[0]->XYZ[0]) > DBL_EPSILON)
                    {
                        x_inpl = false;
                    }
                    if (y_inpl && abs(ElementNode[NumNode]->XYZ[1] - ElementNode[0]->XYZ[1]) > DBL_EPSILON)
                    {
                        y_inpl = false;
                    }
                    if (z_inpl && abs(ElementNode[NumNode]->XYZ[2] - ElementNode[0]->XYZ[2]) > DBL_EPSILON)
                    {
                        z_inpl = false;
                    }
                }
                for (unsigned int NumNode = 0; NumNode < NEN; NumNode++)
                {
                    if (!ElementNode[NumNode]->RotationDOFManuallyInputFlag)
                    {
                        const unsigned int N = ElementNode[NumNode]->NodeNumber;
                        if (x_inpl)
                        {
                            NodeList[N - 1].bcode[4] = 0;
                            NodeList[N - 1].bcode[5] = 0;
                        }
                        else if (y_inpl)
                        {
                            NodeList[N - 1].bcode[3] = 0;
                            NodeList[N - 1].bcode[5] = 0;
                        }
                        else if (z_inpl)
                        {
                            NodeList[N - 1].bcode[3] = 0;
                            NodeList[N - 1].bcode[4] = 0;
                        }
                        else
                        {
                            NodeList[N - 1].bcode[3] = 0;
                            NodeList[N - 1].bcode[4] = 0;
                            NodeList[N - 1].bcode[5] = 0;
                        }
                    }   

                }
            }
		}
	}

	NEQ = 0;
	for (unsigned int np = 0; np < NUMNP; np++)	// Loop over for all node
	{
		for (unsigned int dof = 0; dof < CNode::NDF; dof++)	// Loop over for DOFs of node np
		{
			if (NodeList[np].bcode[dof]) 
				NodeList[np].bcode[dof] = 0;
			else
			{
				NEQ++;
				NodeList[np].bcode[dof] = NEQ;
			}
		}
	}
}

//	Read load case data
bool CDomain::ReadLoadCases()
{
//	Read load data lines
	LoadCases = new CLoadCaseData[NLCASE];	// List all load cases

//	Loop over for all load cases
	for (unsigned int lcase = 0; lcase < NLCASE; lcase++)
    {
        unsigned int LL;
        Input >> LL;
        
        if (LL != lcase + 1)
        {
            cerr << "*** Error *** Load case must be inputted in order !" << endl
            << "   Expected load case : " << lcase + 1 << endl
            << "   Provided load case : " << LL << endl;
            
            return false;
        }

        LoadCases[lcase].Read(Input);
    }

	return true;
}

// Read element data
bool CDomain::ReadElements()
{
    EleGrpList = new CElementGroup[NUMEG];

//	Loop over for all element group
	for (unsigned int EleGrp = 0; EleGrp < NUMEG; EleGrp++)
        if (!EleGrpList[EleGrp].Read(Input))
            return false;
    
    return true;
}

//	Calculate column heights
void CDomain::CalculateColumnHeights()
{
#ifdef _DEBUG_
    COutputter* Output = COutputter::GetInstance();
    *Output << setw(9) << "Ele = " << setw(22) << "Location Matrix" << endl;
#endif

	for (unsigned int EleGrp = 0; EleGrp < NUMEG; EleGrp++)		//	Loop over for all element groups
    {
        CElementGroup& ElementGrp = EleGrpList[EleGrp];
        unsigned int NUME = ElementGrp.GetNUME();
        
		for (unsigned int Ele = 0; Ele < NUME; Ele++)	//	Loop over for all elements in group EleGrp
        {
            CElement& Element = ElementGrp[Ele];

            // Generate location matrix
            Element.GenerateLocationMatrix();
            
#ifdef _DEBUG_
            unsigned int* LocationMatrix = Element.GetLocationMatrix();
            
            *Output << setw(9) << Ele+1;
            for (unsigned int i=0; i<Element.GetND(); i++)
                *Output << setw(5) << LocationMatrix[i];
            *Output << endl;
#endif

            StiffnessMatrix->CalculateColumnHeight(Element.GetLocationMatrix(), Element.GetND());
        }
    }
    
    StiffnessMatrix->CalculateMaximumHalfBandwidth();
    
#ifdef _DEBUG_
    *Output << endl;
	Output->PrintColumnHeights();
#endif

}

bool CDomain::ApplyIncrementalLoad(unsigned int LoadStep, unsigned int LoadCase)
{
    if (LoadCase > NLCASE) 
        return false;
    
    // NSTEP 是在控制卡里读入的总步数
    if (NSTEP == 0) {
        cerr << "*** Error *** NSTEP cannot be 0 in non-linear analysis!" << endl;
        exit(1);
    }

    CLoadCaseData* LoadData = &LoadCases[LoadCase - 1];

    // 计算当前步的加载因子 (假设为等比例加载)
    double load_factor = 1.0 / static_cast<double>(NSTEP);

    // 遍历该载荷工况下的所有集中力
    for (unsigned int lnum = 0; lnum < LoadData->nloads; lnum++)
    {
        // 获取当前节点自由度对应的全局方程编号 (DOF)
        unsigned int dof = NodeList[LoadData->node[lnum] - 1].bcode[LoadData->dof[lnum] - 1];
        
        if (dof) // 如果该自由度是激活的（没有被约束）
        {
            // 计算当前步的力增量 Delta_P
            double delta_P = LoadData->load[lnum] * load_factor;
            
            // 1. 累加到全局总外力向量 F_ext 中
            ForceExt[dof - 1] += delta_P;
        }
    }

    // 2. 准备开始 Newton-Raphson 迭代前，初始化残余力
    // 此时尚未产生新的位移增量，所以内力 F_int 保持上一步的值不变
    // R = F_ext - F_int
    for (unsigned int i = 0; i < NEQ; i++) {
        ResidualForce[i] = ForceExt[i] - ForceInt[i];
    }

    return true;
}

void CDomain::ClearIncrementalDisplacement()
{
    for (unsigned int i = 0; i < NEQ; i++)
    {
        DeltaU[i] = 0.0;
    }
}

//    Allocate storage for matrices Force, ColumnHeights, DiagonalAddress and StiffnessMatrix
//    and calculate the column heights and address of diagonal elements
void CDomain::AllocateMatrices()
{
    //    Allocate for global force/displacement vector
    Force = new double[NEQ]();

    // --- 新增：为非线性向量分配内存，并初始化为0 ---
    ForceExt      = new double[NEQ]();
    ForceInt      = new double[NEQ]();
    ResidualForce = new double[NEQ]();
    DeltaU        = new double[NEQ]();
    
    //  Create the banded stiffness matrix
    StiffnessMatrix = new CSkylineMatrix<double>(NEQ);
    
    //    Calculate column heights
    CalculateColumnHeights();
    
    //    Calculate address of diagonal elements in banded matrix
    StiffnessMatrix->CalculateDiagnoalAddress();
    
    //    Allocate for banded global stiffness matrix
    StiffnessMatrix->Allocate();
    
    COutputter* Output = COutputter::GetInstance();
    Output->OutputTotalSystemData();
}

//	Assemble the banded gloabl stiffness matrix
void CDomain::AssembleStiffnessMatrix()
{
//	Loop over for all element groups
	for (unsigned int EleGrp = 0; EleGrp < NUMEG; EleGrp++)
	{
        CElementGroup& ElementGrp = EleGrpList[EleGrp];
        unsigned int NUME = ElementGrp.GetNUME();

		unsigned int size = ElementGrp[0].SizeOfStiffnessMatrix();
		double* Matrix = new double[size];

//		Loop over for all elements in group EleGrp
		for (unsigned int Ele = 0; Ele < NUME; Ele++)
        {
            CElement& Element = ElementGrp[Ele];
            Element.ElementStiffness(Matrix);
            StiffnessMatrix->Assembly(Matrix, Element.GetLocationMatrix(), Element.GetND());
        }

		delete[] Matrix;
		Matrix = nullptr;
	}

#ifdef _DEBUG_
	COutputter* Output = COutputter::GetInstance();
	Output->PrintStiffnessMatrix();
#endif

}

void CDomain::AssembleTangentStiffness()
{
    StiffnessMatrix->Clear();

    // Loop over for all element groups
    for (unsigned int EleGrp = 0; EleGrp < NUMEG; EleGrp++)
    {
        CElementGroup& ElementGrp = EleGrpList[EleGrp];
        unsigned int NUME = ElementGrp.GetNUME();

        unsigned int size = ElementGrp[0].SizeOfStiffnessMatrix();
        double* Matrix = new double[size];

        // Loop over for all elements in group EleGrp
        for (unsigned int Ele = 0; Ele < NUME; Ele++)
        {
            CElement& Element = ElementGrp[Ele];
            
            // 核心变化：调用专门计算切线刚度的新函数
            Element.ElementTangentStiffness(Matrix); 
            
            // 组装到全局矩阵 (逻辑与线弹性完全相同)
            StiffnessMatrix->Assembly(Matrix, Element.GetLocationMatrix(), Element.GetND());
        }

        delete[] Matrix;
        Matrix = nullptr;
    }
#ifdef _DEBUG_
	COutputter* Output = COutputter::GetInstance();
	Output->PrintStiffnessMatrix();
#endif
}

//	Assemble the global nodal force vector for load case LoadCase
bool CDomain::AssembleForce(unsigned int LoadCase)
{
	if (LoadCase > NLCASE) 
		return false;

	CLoadCaseData* LoadData = &LoadCases[LoadCase - 1];

    clear(Force, NEQ);

//	Loop over for all concentrated loads in load case LoadCase
	for (unsigned int lnum = 0; lnum < LoadData->nloads; lnum++)
	{
		unsigned int dof = NodeList[LoadData->node[lnum] - 1].bcode[LoadData->dof[lnum] - 1];
        
        if(dof) // The DOF is activated
            Force[dof - 1] += LoadData->load[lnum];
	}

	return true;
}

void CDomain::UpdateDisplacements(double *delta_u_iter)
{
    // 遍历全局所有自由度方程
    for (unsigned int i = 0; i < NEQ; i++)
    {
        double delta_u = delta_u_iter[i]; // 当前这轮迭代解出的微位移修正量 δu
        
        // 1. 累加到全局总位移中: U = U + δu
        // 这里的 Force 数组在 solver 求解后充当全局总位移向量
        Force[i] += delta_u;

        // 2. 累加到当前载荷步的累计位移增量中: ΔU = ΔU + δu
        // 这个 DeltaU 未来将被塞进单元里，用来计算当前载荷步的试探应变增量 Δeps = B * ΔU
        DeltaU[i] += delta_u;
    }
}

void CDomain::CalculateInternalForce()
{
    // 1. 每次迭代计算内力前，必须将内力向量清零！
    clear(ForceInt, NEQ);

    // Loop over for all element groups
    for (unsigned int EleGrp = 0; EleGrp < NUMEG; EleGrp++)
	{
        CElementGroup& ElementGrp = EleGrpList[EleGrp];
        unsigned int NUME = ElementGrp.GetNUME();

        // CH8 单元有 8 个节点，每个节点 3 个自由度，所以单元内力向量大小为 24
        double f_int_element[24];

        // Loop over for all elements in group EleGrp
		for (unsigned int Ele = 0; Ele < NUME; Ele++)
        {
            CElement& Element = ElementGrp[Ele];
            
            // 2. 让单元根据当前的总位移（Force数组），计算它自己的内力向量
            // 传入全局总位移指针 Force
            Element.ElementInternalForce(f_int_element, Force);
            
            // 3. 将单元内力 组装到 全局内力向量 ForceInt 中
            // 拿着单元的 LocationMatrix，把这 24 个力精准地累加到全局对应的自由度上去
            unsigned int* LM = Element.GetLocationMatrix();
            for (unsigned int i = 0; i < 24; i++)
            {
                unsigned int global_dof = LM[i];
                if (global_dof) // 如果该自由度激活（未被约束）
                {
                    ForceInt[global_dof - 1] += f_int_element[i];
                }
            }
        }
	}
}

double CDomain::CalculateResidualAndCheckNorm()
{
    double sum_squares = 0.0;

    // 1. 刷新不平衡力向量: R = F_ext - F_int
    // 🚨 注意：此时 ResidualForce 数组里存放的是解完方程的位移增量，
    // 我们直接用 F_ext - F_int 覆盖它，将其变回真正的“不平衡残余力”
    for (unsigned int i = 0; i < NEQ; i++)
    {
        // 计算自由度 i 上的不平衡力
        ResidualForce[i] = ForceExt[i] - ForceInt[i];

        // 2. 累加平方和，用于计算欧几里得范数 (2-Norm)
        sum_squares += ResidualForce[i] * ResidualForce[i];
    }

    // 3. 计算残差范数 (Root of sum of squares)
    double residual_norm = std::sqrt(sum_squares);

    return residual_norm;
}

void CDomain::CommitState()
{
    // 遍历所有的单元组
    for (unsigned int EleGrp = 0; EleGrp < NUMEG; EleGrp++)
    {
        CElementGroup& ElementGrp = EleGrpList[EleGrp];
        unsigned int NUME = ElementGrp.GetNUME();

        // 遍历组内的所有单元
        for (unsigned int Ele = 0; Ele < NUME; Ele++)
        {
            CElement& Element = ElementGrp[Ele];
            
            // 通知当前单元：当前下载荷步已收敛，请提交并更新你内部所有高斯点的历史状态
            Element.ElementCommitState();
        }
    }
}
