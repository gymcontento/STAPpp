/*****************************************************************************/
/*  STAP++ : A C++ FEM code sharing the same input data file with STAP90     */
/*     Computational Dynamics Laboratory                                     */
/*     School of Aerospace Engineering, Tsinghua University                  */
/*                                                                           */
/*     Release 1.11, November 22, 2017                                       */
/*                                                                           */
/*     http://www.comdyn.cn/                                                 */
/*****************************************************************************/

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
//  1、获取节点边界条件信息和坐标信息，使用ReadNodalPoints()函数，存储再NodeLists中
//  1、输出节点信息，使用OutputNodeInfo()函数
//  2、将节点自由度转换为全局方程编号，使用CalculateEquationNumber()函数，
//  存储在NodeList的bcode成员变量中，若节点位移固定，则bcode为0，否则bcode为全局方程编号
//  2、输出全局方程数量，使用OutputEquationNumber()函数
//  3、获取载荷工况信息(有几个载荷工况，每个工况的荷载数据)，使用ReadLoadCases()函数，存储在LoadCases中
//  3、输出载荷工况信息，使用OutputLoadInfo()函数
//  4、获取单元信息和材料信息，单元包括单元类型，每个单元对应的节点
//  和单元材料类型，材料包括材料属性，使用ReadElements()函数，存储在EleGrpList中
//  4、输出单元信息，使用OutputElementInfo()函数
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
// Title是一个长度为256的字符数组，getline函数会将输入的字符串读入Title数组中，直到遇到换行符为止。这样就可以读取输入数据文件中的标题行，并将其存储在Title数组中，以供后续使用。
//Input为什么能跳过第一行文字？
//因为在C++中，输入流对象（如ifstream）在打开文件时会将文件指针定位到文件的开头。当调用getline函数读取第一行时，它会从当前文件指针位置开始读取，直到遇到换行符为止。因此，getline函数会成功读取第一行文本，并将其存储在Title数组中。之后，文件指针会自动移动到下一行的位置，为后续的输入操作做好准备。
	Input.getline(Title, 256);
	Output->OutputHeading();

//	Read the control line
//NUMP、NUMEG、NLCASE和MODEX分别表示节点数量、单元组数量、载荷工况数量和求解模式。通过输入流对象Input读取这些值，并将它们存储在相应的成员变量中，以供后续使用。
	Input >> NUMNP >> NUMEG >> NLCASE >> MODEX;

//	Read nodal point data
	if (ReadNodalPoints())
        Output->OutputNodeInfo();
    else
        return false;

//	Update equation number
	CalculateEquationNumber();
	Output->OutputEquationNumber();

//	Read load data
	if (ReadLoadCases())
        Output->OutputLoadInfo();
    else
        return false;

//	Read element data
//数据包含：单元数量、类型、材料种类数量、材料属性集、每个单元的连接节点数据和选用材料。
//1、知道单元类型和单元材料类型，明确对应的数据存储空间大小，对应函数CalculateMemberSize()。
//2、再根据不同材料组数，开辟新的存储空间个数，对应函数AllocateMaterials()。
//3、将材料数据存储到新开辟的存储材料的空间中，对应函数GetMaterial(mset).Read(Input)。
//4、根据单元数量，开辟新的存储空间个数，对应函数AllocateElements()。
//5、将单元数据（节点编号、材料类型）存储到新开辟的存储单元的空间中，对应函数(*this)[Ele].Read(Input, MaterialList_, NodeList_)。
	if (ReadElements())
        Output->OutputElementInfo();
    else
        return false;

	return true;
}

//	Read nodal point data
//  1、首先根据节点数量分配内存空间，存储在NodeList中
//  2、循环读取每个节点的数据，包括节点编号、坐标和边界条件信息，存储在NodeList中
//  3、在读取每个节点的数据时，检查节点编号是否按照顺序输入，如果不符合要求，输出错误信息并返回false
bool CDomain::ReadNodalPoints()
{

//	Read nodal point data lines
	NodeList = new CNode[NUMNP];

//	Loop over for all nodal points
	for (unsigned int np = 0; np < NUMNP; np++)
    {
		if (!NodeList[np].Read(Input))
			return false;
    
        if (NodeList[np].NodeNumber != np + 1)
        {
            cerr << "*** Error *** Nodes must be inputted in order !" << endl
            << "   Expected node number : " << np + 1 << endl
            << "   Provided node number : " << NodeList[np].NodeNumber << endl;
        
            return false;
        }
    }

	return true;
}

//	Calculate global equation numbers corresponding to every degree of freedom of each node
//  1、首先将全局方程数量NEQ初始化为0
//  2、循环遍历每个节点的每个自由度，检查该自由度是否是非活动的边界条件（bcode[dof]为1表示非活动）。
//  如果是非活动的边界条件，则将bcode[dof]设置为0，表示该自由度不参与全局方程的计算。
//  3、如果该自由度不是非活动的边界条件，则将全局方程数量NEQ加1，并将bcode[dof]设置为NEQ，
//  表示该自由度在全局系统中的位置。
void CDomain::CalculateEquationNumber()
{
	NEQ = 0;
	for (unsigned int np = 0; np < NUMNP; np++)	// Loop over for all node
	{
		for (unsigned int dof = 0; dof < CNode::NDF; dof++)	// Loop over for DOFs of node np
		{
			//if (NodeList[np].bcode[dof]) 是判断当前节点的第dof个自由度是否是非活动的边界条件（bcode[dof]为1表示非活动）。如果是非活动的边界条件，则将bcode[dof]设置为0，表示该自由度不参与全局方程的计算。
			//bcode[dof]=1表示该自由度是非活动的边界条件，不参与全局方程的计算，因此将其设置为0。
			if (NodeList[np].bcode[dof]) 
				NodeList[np].bcode[dof] = 0;
			else
			{
				NEQ++;
				//边界条件代码bcode的值被更新为全局方程编号，表示该自由度在全局系统中的位置。这种编码方式使得在组装全局刚度矩阵和力向量时，可以直接使用bcode来访问对应的方程，从而简化了计算过程。
				NodeList[np].bcode[dof] = NEQ;
			}
		}
	}
}

//	Read load case data
//  1、先分配NLCASE数量的载荷性质存储空间
//  3、循环读取每个载荷工况（荷载场景）的数据
//  2、再根据载荷工况数量，再确定载荷工况序号和lcase + 1是否一致
//  进入载荷存储空间，确定荷载数量，节点编号，作用自由度编号和荷载大小，
//  并存储在LoadCases中
bool CDomain::ReadLoadCases()
{
//	Read load data lines
	LoadCases = new CLoadCaseData[NLCASE];	// List all load cases

//	Loop over for all load cases
	for (unsigned int lcase = 0; lcase < NLCASE; lcase++)
    {
		//LL代表了当前正在读取的载荷工况的编号。通过将LL与lcase + 1进行比较，可以确保载荷工况按照正确的顺序输入。如果LL与预期的载荷工况编号不匹配，程序会输出错误信息并返回false，表示读取载荷工况数据失败。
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
// #ifdef _DEBUG_是一个预处理指令，用于在调试模式下包含特定的代码块。
//在这个代码块中，创建了一个COutputter对象的指针Output，
//并调用了Output->PrintColumnHeights()函数来输出列高信息。
//这段代码仅在调试模式下编译和执行，在发布版本中会被忽略。
#ifdef _DEBUG_
    COutputter* Output = COutputter::GetInstance();
    *Output << setw(9) << "Ele = " << setw(22) << "Location Matrix" << endl;
#endif
	// 外层循环遍历每个单元组（EleGrp），内层循环遍历每个单元（Ele）。
	// 对于每个单元，首先调用GenerateLocationMatrix()函数生成位置矩阵，
	// 然后调用StiffnessMatrix->CalculateColumnHeight()函数计算列高。
	// 位置矩阵是一个数组，存储了每个单元的自由度在全局系统中的位置。
	// 列高是指在全局刚度矩阵中，每一列的非零元素的数量。
	// 通过计算列高，可以确定全局刚度矩阵的带宽，从而优化存储和计算效率。
	// 这里采用了Skyline存储方法，该方案要求刚度矩阵是对称的。
	for (unsigned int EleGrp = 0; EleGrp < NUMEG; EleGrp++)		//	Loop over for all element groups
    {
        CElementGroup& ElementGrp = EleGrpList[EleGrp];
        unsigned int NUME = ElementGrp.GetNUME();
        
		for (unsigned int Ele = 0; Ele < NUME; Ele++)	//	Loop over for all elements in group EleGrp
        {
            CElement& Element = ElementGrp[Ele];

            // Generate location matrix
			// 每个单元的位置矩阵，存储单元节点的全局编号和每个节点的自由度编号。
			// 位置矩阵的生成是通过调用Element.GenerateLocationMatrix()函数实现的。
            Element.GenerateLocationMatrix();
            
#ifdef _DEBUG_
            unsigned int* LocationMatrix = Element.GetLocationMatrix();
            
            *Output << setw(9) << Ele+1;
            for (int i=0; i<Element.GetND(); i++)
                *Output << setw(5) << LocationMatrix[i];
            *Output << endl;
#endif
			// 计算每个单元的列高
			// 列高是指在全局刚度矩阵中，每一列的非零元素的数量。
			// 通过计算列高，可以确定全局刚度矩阵的带宽，从而优化存储和计算效率。
            StiffnessMatrix->CalculateColumnHeight(Element.GetLocationMatrix(), Element.GetND());
        }
    }
    
    StiffnessMatrix->CalculateMaximumHalfBandwidth();
    
#ifdef _DEBUG_
    *Output << endl;
	Output->PrintColumnHeights();
#endif

}

//    Allocate storage for matrices Force, ColumnHeights, DiagonalAddress and StiffnessMatrix
//    and calculate the column heights and address of diagonal elements
void CDomain::AllocateMatrices()
{
    //    Allocate for global force/displacement vector
    Force = new double[NEQ];
    
    //  Create the banded stiffness matrix
	//  CSkylineMatrix是一个模板类
	//  CSkylineMatrix<double>表示创建一个存储类型为double的CSkylineMatrix对象。
	//  这个对象将用于存储全局刚度矩阵的数据。
	//  存储对角元素和对角线以下的元素，以节省内存空间。
    StiffnessMatrix = new CSkylineMatrix<double>(NEQ);
    
    //    Calculate column heights
    CalculateColumnHeights();
    
    //    Calculate address of diagonal elements in banded matrix
	// 注意数据的存储顺序：如果是上三角的存储方式，数据是从上到下的
	// 记住：对角元地址[0]不计数（相当于从1开始），但是存储数据的一维数组中是从0开始的
    StiffnessMatrix->CalculateDiagnoalAddress();
    
    //    Allocate for banded global stiffness matrix
	//  分配全局刚度矩阵的内存空间
	//  这个内存空间将用于存储对角元素和对角线以下的元素，以节省内存空间。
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

