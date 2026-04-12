/*****************************************************************************/
/*  STAP++ : A C++ FEM code sharing the same input data file with STAP90     */
/*     Computational Dynamics Laboratory                                     */
/*     School of Aerospace Engineering, Tsinghua University                  */
/*                                                                           */
/*     Release 1.11, November 22, 2017                                       */
/*                                                                           */
/*     http://www.comdyn.cn/                                                 */
/*****************************************************************************/

#include "ElementGroup.h"
#include "Domain.h"

CNode* CElementGroup::NodeList_ = nullptr;

//! Constructor
CElementGroup::CElementGroup()
{
    if (!NodeList_)
    {
        CDomain* FEMData = CDomain::GetInstance();
        NodeList_ = FEMData->GetNodeList();
    }
    
    ElementType_ = ElementTypes::UNDEFINED;
    
    NUME_ = 0;
    ElementList_ = nullptr;
    
    NUMMAT_ = 0;
    MaterialList_ = nullptr;
}

//! Deconstructor
CElementGroup::~CElementGroup()
{
    if (ElementList_)
        delete [] ElementList_;
    
    if (MaterialList_)
        delete [] MaterialList_;
}

//! operator []
//! For the sake of efficiency, the index bounds are not checked
CElement& CElementGroup::operator[](unsigned int i)
{
    return *(CElement*)((std::size_t)(ElementList_) + i*ElementSize_);
}

//! Return index-th material in this element group
CMaterial& CElementGroup::GetMaterial(unsigned int i)
{
    return *(CMaterial*)((std::size_t)(MaterialList_) + i*MaterialSize_);
}

//! Calculate the size of the derived element and material class
//处理元素类型的函数。
//根据元素类型，计算派生元素类和材料类的大小
//并将其存储在ElementSize_和MaterialSize_成员变量中。
//ElementSize_和MaterialSize_有什么用？
//ElementSize_和MaterialSize_成员变量用于存储派生元素类和材料类的大小信息。这些大小信息对于后续的内存分配和访问操作非常重要，因为它们确保了正确地处理不同类型的元素和材料数据。通过计算并存储这些大小，程序可以在需要时动态地分配内存，并正确地访问和操作这些数据结构，从而实现对不同类型元素和材料的支持。
//这些大小信息将用于后续的内存分配和访问操作，以确保正确地处理不同类型的元素和材料数据。
void CElementGroup::CalculateMemberSize()
{
    switch (ElementType_)
    {
        case ElementTypes::UNDEFINED:
            std::cerr << "Setting element type to UNDEFINED." << std::endl;
            //exit(5)表示程序以状态码5退出，通常表示发生了一个特定的错误。在这个上下文中，exit(5)被用来指示元素类型未定义的错误情况。当程序执行到这个位置时，它会输出一条错误消息，并立即终止程序的执行，返回状态码5给操作系统。这种做法有助于在发生错误时提供明确的反馈，并防止程序继续执行可能导致更严重问题的代码。
            exit(5);
        case ElementTypes::Bar:
            ElementSize_ = sizeof(CBar);
            MaterialSize_ = sizeof(CBarMaterial);
            break;
        case ElementTypes::T3:
            ElementSize_ = sizeof(CT3);
            MaterialSize_ = sizeof(CT3Material);
            break;
        default:
            std::cerr << "Type " << ElementType_ << " not available. See CElementGroup::CalculateMemberSize." << std::endl;
            exit(5);
            break;
    }
}

//! Allocate array of derived elements
void CElementGroup::AllocateElements(std::size_t size)
{
    switch(ElementType_)
    {
        case ElementTypes::Bar:
            ElementList_ = new CBar[size];
            break;
        case ElementTypes::T3:
            ElementList_ = new CT3[size];
            break;
        default:
            std::cerr << "Type " << ElementType_ << " not available. See CElementGroup::AllocateElement." << std::endl;
            exit(5);
    }
}

//! Allocate array of derived materials
void CElementGroup::AllocateMaterials(std::size_t size)
{
    switch(ElementType_)
    {
        case ElementTypes::Bar:
            //MaterialList_存储了CBarMaterial类型的对象
            //因此在分配内存时需要使用new CBarMaterial[size]来创建一个包含size个CBarMaterial对象的数组。
            //这样就可以正确地分配内存并初始化每个CBarMaterial对象，以供后续使用。
            MaterialList_ = new CBarMaterial[size];
            break;
        case ElementTypes::T3:
            MaterialList_ = new CT3Material[size];
            break;
        default:
            std::cerr << "Type " << ElementType_ << " not available. See CElementGroup::AllocateMaterial." << std::endl;
            exit(5);
    }
}

//! Read element group data from stream Input
//数据包含：单元数量、类型、材料种类数量、材料属性集、每个单元的连接节点数据和选用材料。
//1、知道单元类型和单元材料类型，明确对应的数据存储空间大小，对应函数CalculateMemberSize()。
//2、再根据不同材料组数，开辟新的存储空间个数，对应函数AllocateMaterials()。
//3、将材料数据存储到新开辟的存储材料的空间中，对应函数GetMaterial(mset).Read(Input)。
//4、根据单元数量，开辟新的存储空间个数，对应函数AllocateElements()。
//5、将单元数据（节点编号、材料类型）存储到新开辟的存储单元的空间中，对应函数(*this)[Ele].Read(Input, MaterialList_, NodeList_)。

bool CElementGroup::Read(ifstream& Input)
{
    //NUMAT_代表了有几种材料
    Input >> (int&)ElementType_ >> NUME_ >> NUMMAT_;
    
    //处理元素类型的函数。
    //根据元素类型，计算派生元素类和材料类的大小
    //并将其存储在ElementSize_和MaterialSize_成员变量中。
    //这些大小信息将用于后续的内存分配和访问操作，以确保正确地处理不同类型的元素和材料数据。
    CalculateMemberSize();

//  Read material/section property lines
//  为存储不同材料属性集分配内存空间
    AllocateMaterials(NUMMAT_);
    
//  Loop over for all material property sets in this element group
    for (unsigned int mset = 0; mset < NUMMAT_; mset++)
    {
        //GetMaterial(mset)返回当前元素组中第mset个材料属性集的引用。
        //通过调用GetMaterial(mset).Read(Input)，
        //程序将从输入流中读取该材料属性集的数据，并将其存储在相应的材料对象中。
        GetMaterial(mset).Read(Input);
  
        if (GetMaterial(mset).nset != mset + 1)
        {
            cerr << "*** Error *** Material sets must be inputted in order !" << endl
            << "    Expected set : " << mset + 1 << endl
            << "    Provided set : " << GetMaterial(mset).nset << endl;
        
            return false;
        }
    }

//  Read element data lines
    AllocateElements(NUME_);
    
//  Loop over for all elements in this element group
//
    for (unsigned int Ele = 0; Ele < NUME_; Ele++)
    {
        unsigned int N;
        
        Input >> N;    // element number
        
        if (N != Ele + 1)
        {
            cerr << "*** Error *** Elements must be inputted in order !" << endl
            << "    Expected element : " << Ele + 1 << endl
            << "    Provided element : " << N << endl;
            
            return false;
        }
        //NodeList_是在哪定义的
        //NodeList_是CElementGroup类的一个静态成员变量，定义在ElementGroup.h文件中。
        //它是一个指向CNode对象的指针，用于存储节点列表。
        //在CElementGroup类的构造函数中，如果NodeList_尚未被初始化，
        //它会通过调用CDomain::GetInstance()->GetNodeList()来获取节点列表的指针，
        //并将其赋值给NodeList_。这样，所有的CElementGroup对象都可以共享同一个节点列表，
        //从而避免了重复存储节点数据的问题。
        //这里的NodeList传的是哪里的参数？
        //NodeList_是CElementGroup类的一个静态成员变量，定义在ElementGroup.h文件中。
        //它是一个指向CNode对象的指针，用于存储节点列表。
        //在CElementGroup类的构造函数中，如果NodeList_尚未被初始化，
        //它会通过调用CDomain::GetInstance()->GetNodeList()来获取节点列表的指针，
        //并将其赋值给NodeList_。
        //这样，所有的CElementGroup对象都可以共享同一个节点列表，
        //从而避免了重复存储节点数据的问题。
        if (!(*this)[Ele].Read(Input, MaterialList_, NodeList_))
            return false; 
    }

    return true;
}
