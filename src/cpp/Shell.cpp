#include "Shell.h"

CShell::CShell()
{
    NEN_ = 4;	// Each element has 4 nodes
	nodes_ = new CNode*[NEN_];
    
    ND_ = 24;
    LocationMatrix_ = new unsigned int[ND_];

	ElementMaterial_ = nullptr;

	for (int p = 0; p < 20; p++) {
		for (int i = 0; i < 6; i++) {
			m_States[p].stress_converged[i] = 0.0;
			m_States[p].stress_trial[i] = 0.0;
		}
		m_States[p].alpha_converged = 0.0;
		m_States[p].alpha_trial = 0.0;
	}
}

CShell::~CShell()
{
}

bool CShell::Read(ifstream &Input, CMaterial *MaterialSets, CNode *NodeList)
{
	unsigned int MSet;	// Material property set number
	unsigned int N1, N2, N3, N4;	// Node numbers

	Input >> N1 >> N2 >> N3 >> N4 >> MSet;
    ElementMaterial_ = dynamic_cast<CShellMaterial*>(MaterialSets) + MSet - 1;
	nodes_[0] = &NodeList[N1 - 1];
	nodes_[1] = &NodeList[N2 - 1];
	nodes_[2] = &NodeList[N3 - 1];
	nodes_[3] = &NodeList[N4 - 1];

	return true;
}

void CShell::Write(COutputter &output)
{
    output << setw(11) << nodes_[0]->NodeNumber << setw(9) << nodes_[1]->NodeNumber 
		<< setw(9) << nodes_[2]->NodeNumber << setw(9) << nodes_[3]->NodeNumber 
		<< setw(9) << ElementMaterial_->nset << endl;
}

void CShell::GenerateLocationMatrix()
{
	unsigned int i = 0;
    for (unsigned int N = 0; N < NEN_; N++)
    {
        for (unsigned int D = 0; D < 6; D++)
        {
            LocationMatrix_[i++] = nodes_[N]->bcode[D];
        }
    }
}

void CShell::ElementStiffness(double *Matrix)
{
	clear(Matrix, SizeOfStiffnessMatrix());

    double xdir[3];
    double ydir[3];
    double zdir[3];
    xdir[0] = (nodes_[1]->XYZ[0] - nodes_[0]->XYZ[0]);
    xdir[1] = (nodes_[1]->XYZ[1] - nodes_[0]->XYZ[1]);
    xdir[2] = (nodes_[1]->XYZ[2] - nodes_[0]->XYZ[2]);
    ydir[0] = (nodes_[3]->XYZ[0] - nodes_[0]->XYZ[0]);
    ydir[1] = (nodes_[3]->XYZ[1] - nodes_[0]->XYZ[1]);
    ydir[2] = (nodes_[3]->XYZ[2] - nodes_[0]->XYZ[2]);
	double LX2 = xdir[0] * xdir[0] + xdir[1] * xdir[1] + xdir[2] * xdir[2];
    double LX = sqrt(LX2);
    double LY2 = ydir[0] * ydir[0] + ydir[1] * ydir[1] + ydir[2] * ydir[2];
    double LY = sqrt(LY2);
    xdir[0] = xdir[0] / LX;
    xdir[1] = xdir[1] / LX;
    xdir[2] = xdir[2] / LX;
    ydir[0] = ydir[0] / LY;
    ydir[1] = ydir[1] / LY;
    ydir[2] = ydir[2] / LY;
    zdir[0] = xdir[1] * ydir[2] - xdir[2] * ydir[1];
    zdir[1] = xdir[2] * ydir[0] - xdir[0] * ydir[2];
    zdir[2] = xdir[0] * ydir[1] - xdir[1] * ydir[0];
	double a =  LX  * 0.5;
    double b =  LY  * 0.5;

	CShellMaterial* material =
		static_cast<CShellMaterial*>(ElementMaterial_); // Pointer to material of the element

    double nu = material->nu;
	double E = material->E;
	double h = material->h;
	double k = a * b * (E * h * h * h) / (12.0 * (1.0 - nu * nu)); // bending stiffness coefficient
	double k3 = 0.25 * 0.25 * a * b * h * (E / (1.0 - nu * nu)); // membrane stiffness coefficient

	double MatrixLit[78];
	MatrixLit[0] = k * (1/(a*a*a*a) + (1.0*(1.0*(a*a*a*a) - (b*b)*(0.2*(a*a)*nu - 0.7*(a*a))))/((a*a*a*a)*(b*b*b*b)));
	MatrixLit[1] = k * (1.333333333333333/(b*b) - (0.06666666666666667*(4.0*nu - 4.0))/(a*a));
	MatrixLit[2] = k * (1/(b*b*b) + (0.4*nu + 0.1)/((a*a)*b));
	MatrixLit[3] = k * (1.333333333333333/(a*a) - (0.5333333333333333*(0.5*nu - 0.5))/(b*b));
	MatrixLit[4] = k * (-(1.0*nu)/(a*b));
	MatrixLit[5] = k * (- 1.0/(a*a*a) - (1.0*(0.4*nu + 0.1))/(a*(b*b)));
	MatrixLit[6] = k * (1/(a*a*a*a) + (1.0*(1.0*(a*a*a*a) - (b*b)*(0.2*(a*a)*nu - 0.7*(a*a))))/((a*a*a*a)*(b*b*b*b)));
	MatrixLit[7] = k * (1/(a*a*a) - (1.0*(0.1*nu - 0.1))/(a*(b*b)));
	MatrixLit[8] = k * (0.5/(b*b*b) - (1.0*(0.4*nu + 0.1))/((a*a)*b));
	MatrixLit[9] = k * ((0.5*(a*a*a*a) + (b*b)*(0.2*(a*a)*nu - 0.7*(a*a)))/((a*a*a*a)*(b*b*b*b)) - 1.0/(a*a*a*a));
	MatrixLit[10] = k * (1.333333333333333/(b*b) - (0.06666666666666667*(4.0*nu - 4.0))/(a*a));
	MatrixLit[11] = k * (1/(b*b*b) + (0.4*nu + 0.1)/((a*a)*b));
	MatrixLit[12] = k * (0.0);
	MatrixLit[13] = k * (0.6666666666666667/(b*b) + (0.06666666666666667*(4.0*nu - 4.0))/(a*a));
	MatrixLit[14] = k * (0.5/(b*b*b) - (1.0*(0.4*nu + 0.1))/((a*a)*b));
	MatrixLit[15] = k * (1.333333333333333/(a*a) - (0.5333333333333333*(0.5*nu - 0.5))/(b*b));
	MatrixLit[16] = k * (nu/(a*b));
	MatrixLit[17] = k * (1/(a*a*a) + (0.4*nu + 0.1)/(a*(b*b)));
	MatrixLit[18] = k * (0.6666666666666667/(a*a) + (0.06666666666666667*nu - 0.06666666666666667)/(b*b));
	MatrixLit[19] = k * (0.0);
	MatrixLit[20] = k * ((0.1*nu - 0.1)/(a*(b*b)) - 1.0/(a*a*a));
	MatrixLit[21] = k * (1/(a*a*a*a) + (1.0*(1.0*(a*a*a*a) - (b*b)*(0.2*(a*a)*nu - 0.7*(a*a))))/((a*a*a*a)*(b*b*b*b)));
	MatrixLit[22] = k * (0.5/(a*a*a) - (1.0*(0.4*nu + 0.1))/(a*(b*b)));
	MatrixLit[23] = k * ((0.1*nu - 0.1)/((a*a)*b) - 1.0/(b*b*b));
	MatrixLit[24] = k * ((0.5*(b*b*b*b) + (a*a)*(0.2*(b*b)*nu - 0.7*(b*b)))/((a*a*a*a)*(b*b*b*b)) - 1.0/(b*b*b*b));
	MatrixLit[25] = k * (((a*a)*(0.1*nu - 0.1) + 0.5*(b*b))/((a*a*a)*(b*b)));
	MatrixLit[26] = k * (- 0.5/(b*b*b) - (1.0*(0.1*nu - 0.1))/((a*a)*b));
	MatrixLit[27] = k * (- 0.5/(a*a*a*a) - (1.0*(0.5*(a*a*a*a) + (b*b)*(0.2*(a*a)*nu - 0.7*(a*a))))/((a*a*a*a)*(b*b*b*b)));
	MatrixLit[28] = k * (1.333333333333333/(b*b) - (0.06666666666666667*(4.0*nu - 4.0))/(a*a));
	MatrixLit[29] = k * (- 1.0/(b*b*b) - (1.0*(0.4*nu + 0.1))/((a*a)*b));
	MatrixLit[30] = k * (0.0);
	MatrixLit[31] = k * ((0.02222222222222222*(3.0*nu - 3.0))/(a*a) + 0.6666666666666667/(b*b));
	MatrixLit[32] = k * (1/(b*b*b) - (1.0*(0.1*nu - 0.1))/((a*a)*b));
	MatrixLit[33] = k * (0.0);
	MatrixLit[34] = k * (0.3333333333333333/(b*b) - (0.02222222222222222*(3.0*nu - 3.0))/(a*a));
	MatrixLit[35] = k * (((b*b)*(0.1*nu - 0.1) + 0.5*(a*a))/((a*a)*(b*b*b)));
	MatrixLit[36] = k * (1.333333333333333/(a*a) - (0.5333333333333333*(0.5*nu - 0.5))/(b*b));
	MatrixLit[37] = k * (-(1.0*nu)/(a*b));
	MatrixLit[38] = k * (1/(a*a*a) + (0.4*nu + 0.1)/(a*(b*b)));
	MatrixLit[39] = k * (0.6666666666666667/(a*a) + (0.5333333333333333*(0.5*nu - 0.5))/(b*b));
	MatrixLit[40] = k * (0.0);
	MatrixLit[41] = k * (0.5/(a*a*a) - (1.0*(0.4*nu + 0.1))/(a*(b*b)));
	MatrixLit[42] = k * (0.3333333333333333/(a*a) - (1.0*(0.06666666666666667*nu - 0.06666666666666667))/(b*b));
	MatrixLit[43] = k * (0.0);
	MatrixLit[44] = k * (- 0.5/(a*a*a) - (1.0*(0.1*nu - 0.1))/(a*(b*b)));
	MatrixLit[45] = k * (1/(a*a*a*a) + (1.0*(1.0*(a*a*a*a) - (b*b)*(0.2*(a*a)*nu - 0.7*(a*a))))/((a*a*a*a)*(b*b*b*b)));
	MatrixLit[46] = k * ((0.1*nu - 0.1)/(a*(b*b)) - 1.0/(a*a*a));
	MatrixLit[47] = k * (((b*b)*(0.4*nu + 0.1) - 0.5*(a*a))/((a*a)*(b*b*b)));
	MatrixLit[48] = k * ((0.5*(a*a*a*a) + (b*b)*(0.2*(a*a)*nu - 0.7*(a*a)))/((a*a*a*a)*(b*b*b*b)) - 1.0/(a*a*a*a));
	MatrixLit[49] = k * (- 0.5/(a*a*a) - (1.0*(0.1*nu - 0.1))/(a*(b*b)));
	MatrixLit[50] = k * (- 0.5/(b*b*b) - (1.0*(0.1*nu - 0.1))/((a*a)*b));
	MatrixLit[51] = k * (- 0.5/(a*a*a*a) - (1.0*(0.5*(a*a*a*a) + (b*b)*(0.2*(a*a)*nu - 0.7*(a*a))))/((a*a*a*a)*(b*b*b*b)));
	MatrixLit[52] = k * (((a*a)*(0.4*nu + 0.1) - 0.5*(b*b))/((a*a*a)*(b*b)));
	MatrixLit[53] = k * ((0.1*nu - 0.1)/((a*a)*b) - 1.0/(b*b*b));
	MatrixLit[54] = k * ((0.5*(b*b*b*b) + (a*a)*(0.2*(b*b)*nu - 0.7*(b*b)))/((a*a*a*a)*(b*b*b*b)) - 1.0/(b*b*b*b));
	MatrixLit[55] = k * (1.333333333333333/(b*b) - (0.06666666666666667*(4.0*nu - 4.0))/(a*a));
	MatrixLit[56] = k * (- 1.0/(b*b*b) - (1.0*(0.4*nu + 0.1))/((a*a)*b));
	MatrixLit[57] = k * (0.0);
	MatrixLit[58] = k * (0.6666666666666667/(b*b) + (0.06666666666666667*(4.0*nu - 4.0))/(a*a));
	MatrixLit[59] = k * (((b*b)*(0.4*nu + 0.1) - 0.5*(a*a))/((a*a)*(b*b*b)));
	MatrixLit[60] = k * (0.0);
	MatrixLit[61] = k * (0.3333333333333333/(b*b) - (0.02222222222222222*(3.0*nu - 3.0))/(a*a));
	MatrixLit[62] = k * (((b*b)*(0.1*nu - 0.1) + 0.5*(a*a))/((a*a)*(b*b*b)));
	MatrixLit[63] = k * (0.0);
	MatrixLit[64] = k * ((0.02222222222222222*(3.0*nu - 3.0))/(a*a) + 0.6666666666666667/(b*b));
	MatrixLit[65] = k * (1/(b*b*b) - (1.0*(0.1*nu - 0.1))/((a*a)*b));
	MatrixLit[66] = k * (1.333333333333333/(a*a) - (0.5333333333333333*(0.5*nu - 0.5))/(b*b));
	MatrixLit[67] = k * (nu/(a*b));
	MatrixLit[68] = k * (- 1.0/(a*a*a) - (1.0*(0.4*nu + 0.1))/(a*(b*b)));
	MatrixLit[69] = k * (0.6666666666666667/(a*a) + (0.06666666666666667*nu - 0.06666666666666667)/(b*b));
	MatrixLit[70] = k * (0.0);
	MatrixLit[71] = k * (1/(a*a*a) - (0.2*(0.5*nu - 0.5))/(a*(b*b)));
	MatrixLit[72] = k * (0.3333333333333333/(a*a) - (1.0*(0.06666666666666667*nu - 0.06666666666666667))/(b*b));
	MatrixLit[73] = k * (0.0);
	MatrixLit[74] = k * (((a*a)*(0.1*nu - 0.1) + 0.5*(b*b))/((a*a*a)*(b*b)));
	MatrixLit[75] = k * (0.6666666666666667/(a*a) + (0.5333333333333333*(0.5*nu - 0.5))/(b*b));
	MatrixLit[76] = k * (0.0);
	MatrixLit[77] = k * (((a*a)*(0.4*nu + 0.1) - 0.5*(b*b))/((a*a*a)*(b*b)));
#ifdef _DEBUG_
    // for (unsigned int i = 0; i < 78; ++i)
    // {
    //     cout << "Matrix element " << i << " is " << MatrixLit[i] << endl;
    // };
#endif
	Matrix[0] = MatrixLit[0]*zdir[0]*zdir[0];
	Matrix[1] = MatrixLit[0]*zdir[1]*zdir[1];
	Matrix[2] = MatrixLit[0]*zdir[0]*zdir[1];
	Matrix[3] = MatrixLit[0]*zdir[2]*zdir[2];
	Matrix[4] = MatrixLit[0]*zdir[1]*zdir[2];
	Matrix[5] = MatrixLit[0]*zdir[0]*zdir[2];
	Matrix[6] = xdir[0]*(MatrixLit[1]*xdir[0] + MatrixLit[4]*ydir[0]) + ydir[0]*(MatrixLit[4]*xdir[0] + MatrixLit[3]*ydir[0]);
	Matrix[7] = MatrixLit[2]*xdir[0]*zdir[2] + MatrixLit[5]*ydir[0]*zdir[2];
	Matrix[8] = MatrixLit[2]*xdir[0]*zdir[1] + MatrixLit[5]*ydir[0]*zdir[1];
	Matrix[9] = MatrixLit[2]*xdir[0]*zdir[0] + MatrixLit[5]*ydir[0]*zdir[0];
	Matrix[10] = xdir[1]*(MatrixLit[1]*xdir[1] + MatrixLit[4]*ydir[1]) + ydir[1]*(MatrixLit[4]*xdir[1] + MatrixLit[3]*ydir[1]);
	Matrix[11] = xdir[1]*(MatrixLit[1]*xdir[0] + MatrixLit[4]*ydir[0]) + ydir[1]*(MatrixLit[4]*xdir[0] + MatrixLit[3]*ydir[0]);
	Matrix[12] = MatrixLit[2]*xdir[1]*zdir[2] + MatrixLit[5]*ydir[1]*zdir[2];
	Matrix[13] = MatrixLit[2]*xdir[1]*zdir[1] + MatrixLit[5]*ydir[1]*zdir[1];
	Matrix[14] = MatrixLit[2]*xdir[1]*zdir[0] + MatrixLit[5]*ydir[1]*zdir[0];
	Matrix[15] = xdir[2]*(MatrixLit[1]*xdir[2] + MatrixLit[4]*ydir[2]) + ydir[2]*(MatrixLit[4]*xdir[2] + MatrixLit[3]*ydir[2]);
	Matrix[16] = xdir[2]*(MatrixLit[1]*xdir[1] + MatrixLit[4]*ydir[1]) + ydir[2]*(MatrixLit[4]*xdir[1] + MatrixLit[3]*ydir[1]);
	Matrix[17] = xdir[2]*(MatrixLit[1]*xdir[0] + MatrixLit[4]*ydir[0]) + ydir[2]*(MatrixLit[4]*xdir[0] + MatrixLit[3]*ydir[0]);
	Matrix[18] = MatrixLit[2]*xdir[2]*zdir[2] + MatrixLit[5]*ydir[2]*zdir[2];
	Matrix[19] = MatrixLit[2]*xdir[2]*zdir[1] + MatrixLit[5]*ydir[2]*zdir[1];
	Matrix[20] = MatrixLit[2]*xdir[2]*zdir[0] + MatrixLit[5]*ydir[2]*zdir[0];
	Matrix[21] = MatrixLit[6]*zdir[0]*zdir[0];
	Matrix[22] = zdir[0]*(MatrixLit[8]*xdir[2] + MatrixLit[7]*ydir[2]);
	Matrix[23] = zdir[0]*(MatrixLit[8]*xdir[1] + MatrixLit[7]*ydir[1]);
	Matrix[24] = zdir[0]*(MatrixLit[8]*xdir[0] + MatrixLit[7]*ydir[0]);
	Matrix[25] = MatrixLit[9]*zdir[0]*zdir[2];
	Matrix[26] = MatrixLit[9]*zdir[0]*zdir[1];
	Matrix[27] = MatrixLit[9]*zdir[0]*zdir[0];
	Matrix[28] = MatrixLit[6]*zdir[1]*zdir[1];
	Matrix[29] = MatrixLit[6]*zdir[0]*zdir[1];
	Matrix[30] = zdir[1]*(MatrixLit[8]*xdir[2] + MatrixLit[7]*ydir[2]);
	Matrix[31] = zdir[1]*(MatrixLit[8]*xdir[1] + MatrixLit[7]*ydir[1]);
	Matrix[32] = zdir[1]*(MatrixLit[8]*xdir[0] + MatrixLit[7]*ydir[0]);
	Matrix[33] = MatrixLit[9]*zdir[1]*zdir[2];
	Matrix[34] = MatrixLit[9]*zdir[1]*zdir[1];
	Matrix[35] = MatrixLit[9]*zdir[0]*zdir[1];
	Matrix[36] = MatrixLit[6]*zdir[2]*zdir[2];
	Matrix[37] = MatrixLit[6]*zdir[1]*zdir[2];
	Matrix[38] = MatrixLit[6]*zdir[0]*zdir[2];
	Matrix[39] = zdir[2]*(MatrixLit[8]*xdir[2] + MatrixLit[7]*ydir[2]);
	Matrix[40] = zdir[2]*(MatrixLit[8]*xdir[1] + MatrixLit[7]*ydir[1]);
	Matrix[41] = zdir[2]*(MatrixLit[8]*xdir[0] + MatrixLit[7]*ydir[0]);
	Matrix[42] = MatrixLit[9]*zdir[2]*zdir[2];
	Matrix[43] = MatrixLit[9]*zdir[1]*zdir[2];
	Matrix[44] = MatrixLit[9]*zdir[0]*zdir[2];
	Matrix[45] = xdir[0]*(MatrixLit[10]*xdir[0] + MatrixLit[16]*ydir[0]) + ydir[0]*(MatrixLit[16]*xdir[0] + MatrixLit[15]*ydir[0]);
	Matrix[46] = MatrixLit[11]*xdir[0]*zdir[2] + MatrixLit[17]*ydir[0]*zdir[2];
	Matrix[47] = MatrixLit[11]*xdir[0]*zdir[1] + MatrixLit[17]*ydir[0]*zdir[1];
	Matrix[48] = MatrixLit[11]*xdir[0]*zdir[0] + MatrixLit[17]*ydir[0]*zdir[0];
	Matrix[49] = xdir[0]*(MatrixLit[13]*xdir[2] + MatrixLit[12]*ydir[2]) + ydir[0]*(MatrixLit[19]*xdir[2] + MatrixLit[18]*ydir[2]);
	Matrix[50] = xdir[0]*(MatrixLit[13]*xdir[1] + MatrixLit[12]*ydir[1]) + ydir[0]*(MatrixLit[19]*xdir[1] + MatrixLit[18]*ydir[1]);
	Matrix[51] = xdir[0]*(MatrixLit[13]*xdir[0] + MatrixLit[12]*ydir[0]) + ydir[0]*(MatrixLit[19]*xdir[0] + MatrixLit[18]*ydir[0]);
	Matrix[52] = MatrixLit[14]*xdir[0]*zdir[2] + MatrixLit[20]*ydir[0]*zdir[2];
	Matrix[53] = MatrixLit[14]*xdir[0]*zdir[1] + MatrixLit[20]*ydir[0]*zdir[1];
	Matrix[54] = MatrixLit[14]*xdir[0]*zdir[0] + MatrixLit[20]*ydir[0]*zdir[0];
	Matrix[55] = xdir[1]*(MatrixLit[10]*xdir[1] + MatrixLit[16]*ydir[1]) + ydir[1]*(MatrixLit[16]*xdir[1] + MatrixLit[15]*ydir[1]);
	Matrix[56] = xdir[1]*(MatrixLit[10]*xdir[0] + MatrixLit[16]*ydir[0]) + ydir[1]*(MatrixLit[16]*xdir[0] + MatrixLit[15]*ydir[0]);
	Matrix[57] = MatrixLit[11]*xdir[1]*zdir[2] + MatrixLit[17]*ydir[1]*zdir[2];
	Matrix[58] = MatrixLit[11]*xdir[1]*zdir[1] + MatrixLit[17]*ydir[1]*zdir[1];
	Matrix[59] = MatrixLit[11]*xdir[1]*zdir[0] + MatrixLit[17]*ydir[1]*zdir[0];
	Matrix[60] = xdir[1]*(MatrixLit[13]*xdir[2] + MatrixLit[12]*ydir[2]) + ydir[1]*(MatrixLit[19]*xdir[2] + MatrixLit[18]*ydir[2]);
	Matrix[61] = xdir[1]*(MatrixLit[13]*xdir[1] + MatrixLit[12]*ydir[1]) + ydir[1]*(MatrixLit[19]*xdir[1] + MatrixLit[18]*ydir[1]);
	Matrix[62] = xdir[1]*(MatrixLit[13]*xdir[0] + MatrixLit[12]*ydir[0]) + ydir[1]*(MatrixLit[19]*xdir[0] + MatrixLit[18]*ydir[0]);
	Matrix[63] = MatrixLit[14]*xdir[1]*zdir[2] + MatrixLit[20]*ydir[1]*zdir[2];
	Matrix[64] = MatrixLit[14]*xdir[1]*zdir[1] + MatrixLit[20]*ydir[1]*zdir[1];
	Matrix[65] = MatrixLit[14]*xdir[1]*zdir[0] + MatrixLit[20]*ydir[1]*zdir[0];
	Matrix[66] = xdir[2]*(MatrixLit[10]*xdir[2] + MatrixLit[16]*ydir[2]) + ydir[2]*(MatrixLit[16]*xdir[2] + MatrixLit[15]*ydir[2]);
	Matrix[67] = xdir[2]*(MatrixLit[10]*xdir[1] + MatrixLit[16]*ydir[1]) + ydir[2]*(MatrixLit[16]*xdir[1] + MatrixLit[15]*ydir[1]);
	Matrix[68] = xdir[2]*(MatrixLit[10]*xdir[0] + MatrixLit[16]*ydir[0]) + ydir[2]*(MatrixLit[16]*xdir[0] + MatrixLit[15]*ydir[0]);
	Matrix[69] = MatrixLit[11]*xdir[2]*zdir[2] + MatrixLit[17]*ydir[2]*zdir[2];
	Matrix[70] = MatrixLit[11]*xdir[2]*zdir[1] + MatrixLit[17]*ydir[2]*zdir[1];
	Matrix[71] = MatrixLit[11]*xdir[2]*zdir[0] + MatrixLit[17]*ydir[2]*zdir[0];
	Matrix[72] = xdir[2]*(MatrixLit[13]*xdir[2] + MatrixLit[12]*ydir[2]) + ydir[2]*(MatrixLit[19]*xdir[2] + MatrixLit[18]*ydir[2]);
	Matrix[73] = xdir[2]*(MatrixLit[13]*xdir[1] + MatrixLit[12]*ydir[1]) + ydir[2]*(MatrixLit[19]*xdir[1] + MatrixLit[18]*ydir[1]);
	Matrix[74] = xdir[2]*(MatrixLit[13]*xdir[0] + MatrixLit[12]*ydir[0]) + ydir[2]*(MatrixLit[19]*xdir[0] + MatrixLit[18]*ydir[0]);
	Matrix[75] = MatrixLit[14]*xdir[2]*zdir[2] + MatrixLit[20]*ydir[2]*zdir[2];
	Matrix[76] = MatrixLit[14]*xdir[2]*zdir[1] + MatrixLit[20]*ydir[2]*zdir[1];
	Matrix[77] = MatrixLit[14]*xdir[2]*zdir[0] + MatrixLit[20]*ydir[2]*zdir[0];
	Matrix[78] = MatrixLit[21]*zdir[0]*zdir[0];
	Matrix[79] = zdir[0]*(MatrixLit[23]*xdir[2] + MatrixLit[22]*ydir[2]);
	Matrix[80] = zdir[0]*(MatrixLit[23]*xdir[1] + MatrixLit[22]*ydir[1]);
	Matrix[81] = zdir[0]*(MatrixLit[23]*xdir[0] + MatrixLit[22]*ydir[0]);
	Matrix[82] = MatrixLit[24]*zdir[0]*zdir[2];
	Matrix[83] = MatrixLit[24]*zdir[0]*zdir[1];
	Matrix[84] = MatrixLit[24]*zdir[0]*zdir[0];
	Matrix[85] = zdir[0]*(MatrixLit[26]*xdir[2] + MatrixLit[25]*ydir[2]);
	Matrix[86] = zdir[0]*(MatrixLit[26]*xdir[1] + MatrixLit[25]*ydir[1]);
	Matrix[87] = zdir[0]*(MatrixLit[26]*xdir[0] + MatrixLit[25]*ydir[0]);
	Matrix[88] = MatrixLit[27]*zdir[0]*zdir[2];
	Matrix[89] = MatrixLit[27]*zdir[0]*zdir[1];
	Matrix[90] = MatrixLit[27]*zdir[0]*zdir[0];
	Matrix[91] = MatrixLit[21]*zdir[1]*zdir[1];
	Matrix[92] = MatrixLit[21]*zdir[0]*zdir[1];
	Matrix[93] = zdir[1]*(MatrixLit[23]*xdir[2] + MatrixLit[22]*ydir[2]);
	Matrix[94] = zdir[1]*(MatrixLit[23]*xdir[1] + MatrixLit[22]*ydir[1]);
	Matrix[95] = zdir[1]*(MatrixLit[23]*xdir[0] + MatrixLit[22]*ydir[0]);
	Matrix[96] = MatrixLit[24]*zdir[1]*zdir[2];
	Matrix[97] = MatrixLit[24]*zdir[1]*zdir[1];
	Matrix[98] = MatrixLit[24]*zdir[0]*zdir[1];
	Matrix[99] = zdir[1]*(MatrixLit[26]*xdir[2] + MatrixLit[25]*ydir[2]);
	Matrix[100] = zdir[1]*(MatrixLit[26]*xdir[1] + MatrixLit[25]*ydir[1]);
	Matrix[101] = zdir[1]*(MatrixLit[26]*xdir[0] + MatrixLit[25]*ydir[0]);
	Matrix[102] = MatrixLit[27]*zdir[1]*zdir[2];
	Matrix[103] = MatrixLit[27]*zdir[1]*zdir[1];
	Matrix[104] = MatrixLit[27]*zdir[0]*zdir[1];
	Matrix[105] = MatrixLit[21]*zdir[2]*zdir[2];
	Matrix[106] = MatrixLit[21]*zdir[1]*zdir[2];
	Matrix[107] = MatrixLit[21]*zdir[0]*zdir[2];
	Matrix[108] = zdir[2]*(MatrixLit[23]*xdir[2] + MatrixLit[22]*ydir[2]);
	Matrix[109] = zdir[2]*(MatrixLit[23]*xdir[1] + MatrixLit[22]*ydir[1]);
	Matrix[110] = zdir[2]*(MatrixLit[23]*xdir[0] + MatrixLit[22]*ydir[0]);
	Matrix[111] = MatrixLit[24]*zdir[2]*zdir[2];
	Matrix[112] = MatrixLit[24]*zdir[1]*zdir[2];
	Matrix[113] = MatrixLit[24]*zdir[0]*zdir[2];
	Matrix[114] = zdir[2]*(MatrixLit[26]*xdir[2] + MatrixLit[25]*ydir[2]);
	Matrix[115] = zdir[2]*(MatrixLit[26]*xdir[1] + MatrixLit[25]*ydir[1]);
	Matrix[116] = zdir[2]*(MatrixLit[26]*xdir[0] + MatrixLit[25]*ydir[0]);
	Matrix[117] = MatrixLit[27]*zdir[2]*zdir[2];
	Matrix[118] = MatrixLit[27]*zdir[1]*zdir[2];
	Matrix[119] = MatrixLit[27]*zdir[0]*zdir[2];
	Matrix[120] = xdir[0]*(MatrixLit[28]*xdir[0] + MatrixLit[37]*ydir[0]) + ydir[0]*(MatrixLit[37]*xdir[0] + MatrixLit[36]*ydir[0]);
	Matrix[121] = MatrixLit[29]*xdir[0]*zdir[2] + MatrixLit[38]*ydir[0]*zdir[2];
	Matrix[122] = MatrixLit[29]*xdir[0]*zdir[1] + MatrixLit[38]*ydir[0]*zdir[1];
	Matrix[123] = MatrixLit[29]*xdir[0]*zdir[0] + MatrixLit[38]*ydir[0]*zdir[0];
	Matrix[124] = xdir[0]*(MatrixLit[31]*xdir[2] + MatrixLit[30]*ydir[2]) + ydir[0]*(MatrixLit[40]*xdir[2] + MatrixLit[39]*ydir[2]);
	Matrix[125] = xdir[0]*(MatrixLit[31]*xdir[1] + MatrixLit[30]*ydir[1]) + ydir[0]*(MatrixLit[40]*xdir[1] + MatrixLit[39]*ydir[1]);
	Matrix[126] = xdir[0]*(MatrixLit[31]*xdir[0] + MatrixLit[30]*ydir[0]) + ydir[0]*(MatrixLit[40]*xdir[0] + MatrixLit[39]*ydir[0]);
	Matrix[127] = MatrixLit[32]*xdir[0]*zdir[2] + MatrixLit[41]*ydir[0]*zdir[2];
	Matrix[128] = MatrixLit[32]*xdir[0]*zdir[1] + MatrixLit[41]*ydir[0]*zdir[1];
	Matrix[129] = MatrixLit[32]*xdir[0]*zdir[0] + MatrixLit[41]*ydir[0]*zdir[0];
	Matrix[130] = xdir[0]*(MatrixLit[34]*xdir[2] + MatrixLit[33]*ydir[2]) + ydir[0]*(MatrixLit[43]*xdir[2] + MatrixLit[42]*ydir[2]);
	Matrix[131] = xdir[0]*(MatrixLit[34]*xdir[1] + MatrixLit[33]*ydir[1]) + ydir[0]*(MatrixLit[43]*xdir[1] + MatrixLit[42]*ydir[1]);
	Matrix[132] = xdir[0]*(MatrixLit[34]*xdir[0] + MatrixLit[33]*ydir[0]) + ydir[0]*(MatrixLit[43]*xdir[0] + MatrixLit[42]*ydir[0]);
	Matrix[133] = MatrixLit[35]*xdir[0]*zdir[2] + MatrixLit[44]*ydir[0]*zdir[2];
	Matrix[134] = MatrixLit[35]*xdir[0]*zdir[1] + MatrixLit[44]*ydir[0]*zdir[1];
	Matrix[135] = MatrixLit[35]*xdir[0]*zdir[0] + MatrixLit[44]*ydir[0]*zdir[0];
	Matrix[136] = xdir[1]*(MatrixLit[28]*xdir[1] + MatrixLit[37]*ydir[1]) + ydir[1]*(MatrixLit[37]*xdir[1] + MatrixLit[36]*ydir[1]);
	Matrix[137] = xdir[1]*(MatrixLit[28]*xdir[0] + MatrixLit[37]*ydir[0]) + ydir[1]*(MatrixLit[37]*xdir[0] + MatrixLit[36]*ydir[0]);
	Matrix[138] = MatrixLit[29]*xdir[1]*zdir[2] + MatrixLit[38]*ydir[1]*zdir[2];
	Matrix[139] = MatrixLit[29]*xdir[1]*zdir[1] + MatrixLit[38]*ydir[1]*zdir[1];
	Matrix[140] = MatrixLit[29]*xdir[1]*zdir[0] + MatrixLit[38]*ydir[1]*zdir[0];
	Matrix[141] = xdir[1]*(MatrixLit[31]*xdir[2] + MatrixLit[30]*ydir[2]) + ydir[1]*(MatrixLit[40]*xdir[2] + MatrixLit[39]*ydir[2]);
	Matrix[142] = xdir[1]*(MatrixLit[31]*xdir[1] + MatrixLit[30]*ydir[1]) + ydir[1]*(MatrixLit[40]*xdir[1] + MatrixLit[39]*ydir[1]);
	Matrix[143] = xdir[1]*(MatrixLit[31]*xdir[0] + MatrixLit[30]*ydir[0]) + ydir[1]*(MatrixLit[40]*xdir[0] + MatrixLit[39]*ydir[0]);
	Matrix[144] = MatrixLit[32]*xdir[1]*zdir[2] + MatrixLit[41]*ydir[1]*zdir[2];
	Matrix[145] = MatrixLit[32]*xdir[1]*zdir[1] + MatrixLit[41]*ydir[1]*zdir[1];
	Matrix[146] = MatrixLit[32]*xdir[1]*zdir[0] + MatrixLit[41]*ydir[1]*zdir[0];
	Matrix[147] = xdir[1]*(MatrixLit[34]*xdir[2] + MatrixLit[33]*ydir[2]) + ydir[1]*(MatrixLit[43]*xdir[2] + MatrixLit[42]*ydir[2]);
	Matrix[148] = xdir[1]*(MatrixLit[34]*xdir[1] + MatrixLit[33]*ydir[1]) + ydir[1]*(MatrixLit[43]*xdir[1] + MatrixLit[42]*ydir[1]);
	Matrix[149] = xdir[1]*(MatrixLit[34]*xdir[0] + MatrixLit[33]*ydir[0]) + ydir[1]*(MatrixLit[43]*xdir[0] + MatrixLit[42]*ydir[0]);
	Matrix[150] = MatrixLit[35]*xdir[1]*zdir[2] + MatrixLit[44]*ydir[1]*zdir[2];
	Matrix[151] = MatrixLit[35]*xdir[1]*zdir[1] + MatrixLit[44]*ydir[1]*zdir[1];
	Matrix[152] = MatrixLit[35]*xdir[1]*zdir[0] + MatrixLit[44]*ydir[1]*zdir[0];
	Matrix[153] = xdir[2]*(MatrixLit[28]*xdir[2] + MatrixLit[37]*ydir[2]) + ydir[2]*(MatrixLit[37]*xdir[2] + MatrixLit[36]*ydir[2]);
	Matrix[154] = xdir[2]*(MatrixLit[28]*xdir[1] + MatrixLit[37]*ydir[1]) + ydir[2]*(MatrixLit[37]*xdir[1] + MatrixLit[36]*ydir[1]);
	Matrix[155] = xdir[2]*(MatrixLit[28]*xdir[0] + MatrixLit[37]*ydir[0]) + ydir[2]*(MatrixLit[37]*xdir[0] + MatrixLit[36]*ydir[0]);
	Matrix[156] = MatrixLit[29]*xdir[2]*zdir[2] + MatrixLit[38]*ydir[2]*zdir[2];
	Matrix[157] = MatrixLit[29]*xdir[2]*zdir[1] + MatrixLit[38]*ydir[2]*zdir[1];
	Matrix[158] = MatrixLit[29]*xdir[2]*zdir[0] + MatrixLit[38]*ydir[2]*zdir[0];
	Matrix[159] = xdir[2]*(MatrixLit[31]*xdir[2] + MatrixLit[30]*ydir[2]) + ydir[2]*(MatrixLit[40]*xdir[2] + MatrixLit[39]*ydir[2]);
	Matrix[160] = xdir[2]*(MatrixLit[31]*xdir[1] + MatrixLit[30]*ydir[1]) + ydir[2]*(MatrixLit[40]*xdir[1] + MatrixLit[39]*ydir[1]);
	Matrix[161] = xdir[2]*(MatrixLit[31]*xdir[0] + MatrixLit[30]*ydir[0]) + ydir[2]*(MatrixLit[40]*xdir[0] + MatrixLit[39]*ydir[0]);
	Matrix[162] = MatrixLit[32]*xdir[2]*zdir[2] + MatrixLit[41]*ydir[2]*zdir[2];
	Matrix[163] = MatrixLit[32]*xdir[2]*zdir[1] + MatrixLit[41]*ydir[2]*zdir[1];
	Matrix[164] = MatrixLit[32]*xdir[2]*zdir[0] + MatrixLit[41]*ydir[2]*zdir[0];
	Matrix[165] = xdir[2]*(MatrixLit[34]*xdir[2] + MatrixLit[33]*ydir[2]) + ydir[2]*(MatrixLit[43]*xdir[2] + MatrixLit[42]*ydir[2]);
	Matrix[166] = xdir[2]*(MatrixLit[34]*xdir[1] + MatrixLit[33]*ydir[1]) + ydir[2]*(MatrixLit[43]*xdir[1] + MatrixLit[42]*ydir[1]);
	Matrix[167] = xdir[2]*(MatrixLit[34]*xdir[0] + MatrixLit[33]*ydir[0]) + ydir[2]*(MatrixLit[43]*xdir[0] + MatrixLit[42]*ydir[0]);
	Matrix[168] = MatrixLit[35]*xdir[2]*zdir[2] + MatrixLit[44]*ydir[2]*zdir[2];
	Matrix[169] = MatrixLit[35]*xdir[2]*zdir[1] + MatrixLit[44]*ydir[2]*zdir[1];
	Matrix[170] = MatrixLit[35]*xdir[2]*zdir[0] + MatrixLit[44]*ydir[2]*zdir[0];
	Matrix[171] = MatrixLit[45]*zdir[0]*zdir[0];
	Matrix[172] = zdir[0]*(MatrixLit[47]*xdir[2] + MatrixLit[46]*ydir[2]);
	Matrix[173] = zdir[0]*(MatrixLit[47]*xdir[1] + MatrixLit[46]*ydir[1]);
	Matrix[174] = zdir[0]*(MatrixLit[47]*xdir[0] + MatrixLit[46]*ydir[0]);
	Matrix[175] = MatrixLit[48]*zdir[0]*zdir[2];
	Matrix[176] = MatrixLit[48]*zdir[0]*zdir[1];
	Matrix[177] = MatrixLit[48]*zdir[0]*zdir[0];
	Matrix[178] = zdir[0]*(MatrixLit[50]*xdir[2] + MatrixLit[49]*ydir[2]);
	Matrix[179] = zdir[0]*(MatrixLit[50]*xdir[1] + MatrixLit[49]*ydir[1]);
	Matrix[180] = zdir[0]*(MatrixLit[50]*xdir[0] + MatrixLit[49]*ydir[0]);
	Matrix[181] = MatrixLit[51]*zdir[0]*zdir[2];
	Matrix[182] = MatrixLit[51]*zdir[0]*zdir[1];
	Matrix[183] = MatrixLit[51]*zdir[0]*zdir[0];
	Matrix[184] = zdir[0]*(MatrixLit[53]*xdir[2] + MatrixLit[52]*ydir[2]);
	Matrix[185] = zdir[0]*(MatrixLit[53]*xdir[1] + MatrixLit[52]*ydir[1]);
	Matrix[186] = zdir[0]*(MatrixLit[53]*xdir[0] + MatrixLit[52]*ydir[0]);
	Matrix[187] = MatrixLit[54]*zdir[0]*zdir[2];
	Matrix[188] = MatrixLit[54]*zdir[0]*zdir[1];
	Matrix[189] = MatrixLit[54]*zdir[0]*zdir[0];
	Matrix[190] = MatrixLit[45]*zdir[1]*zdir[1];
	Matrix[191] = MatrixLit[45]*zdir[0]*zdir[1];
	Matrix[192] = zdir[1]*(MatrixLit[47]*xdir[2] + MatrixLit[46]*ydir[2]);
	Matrix[193] = zdir[1]*(MatrixLit[47]*xdir[1] + MatrixLit[46]*ydir[1]);
	Matrix[194] = zdir[1]*(MatrixLit[47]*xdir[0] + MatrixLit[46]*ydir[0]);
	Matrix[195] = MatrixLit[48]*zdir[1]*zdir[2];
	Matrix[196] = MatrixLit[48]*zdir[1]*zdir[1];
	Matrix[197] = MatrixLit[48]*zdir[0]*zdir[1];
	Matrix[198] = zdir[1]*(MatrixLit[50]*xdir[2] + MatrixLit[49]*ydir[2]);
	Matrix[199] = zdir[1]*(MatrixLit[50]*xdir[1] + MatrixLit[49]*ydir[1]);
	Matrix[200] = zdir[1]*(MatrixLit[50]*xdir[0] + MatrixLit[49]*ydir[0]);
	Matrix[201] = MatrixLit[51]*zdir[1]*zdir[2];
	Matrix[202] = MatrixLit[51]*zdir[1]*zdir[1];
	Matrix[203] = MatrixLit[51]*zdir[0]*zdir[1];
	Matrix[204] = zdir[1]*(MatrixLit[53]*xdir[2] + MatrixLit[52]*ydir[2]);
	Matrix[205] = zdir[1]*(MatrixLit[53]*xdir[1] + MatrixLit[52]*ydir[1]);
	Matrix[206] = zdir[1]*(MatrixLit[53]*xdir[0] + MatrixLit[52]*ydir[0]);
	Matrix[207] = MatrixLit[54]*zdir[1]*zdir[2];
	Matrix[208] = MatrixLit[54]*zdir[1]*zdir[1];
	Matrix[209] = MatrixLit[54]*zdir[0]*zdir[1];
	Matrix[210] = MatrixLit[45]*zdir[2]*zdir[2];
	Matrix[211] = MatrixLit[45]*zdir[1]*zdir[2];
	Matrix[212] = MatrixLit[45]*zdir[0]*zdir[2];
	Matrix[213] = zdir[2]*(MatrixLit[47]*xdir[2] + MatrixLit[46]*ydir[2]);
	Matrix[214] = zdir[2]*(MatrixLit[47]*xdir[1] + MatrixLit[46]*ydir[1]);
	Matrix[215] = zdir[2]*(MatrixLit[47]*xdir[0] + MatrixLit[46]*ydir[0]);
	Matrix[216] = MatrixLit[48]*zdir[2]*zdir[2];
	Matrix[217] = MatrixLit[48]*zdir[1]*zdir[2];
	Matrix[218] = MatrixLit[48]*zdir[0]*zdir[2];
	Matrix[219] = zdir[2]*(MatrixLit[50]*xdir[2] + MatrixLit[49]*ydir[2]);
	Matrix[220] = zdir[2]*(MatrixLit[50]*xdir[1] + MatrixLit[49]*ydir[1]);
	Matrix[221] = zdir[2]*(MatrixLit[50]*xdir[0] + MatrixLit[49]*ydir[0]);
	Matrix[222] = MatrixLit[51]*zdir[2]*zdir[2];
	Matrix[223] = MatrixLit[51]*zdir[1]*zdir[2];
	Matrix[224] = MatrixLit[51]*zdir[0]*zdir[2];
	Matrix[225] = zdir[2]*(MatrixLit[53]*xdir[2] + MatrixLit[52]*ydir[2]);
	Matrix[226] = zdir[2]*(MatrixLit[53]*xdir[1] + MatrixLit[52]*ydir[1]);
	Matrix[227] = zdir[2]*(MatrixLit[53]*xdir[0] + MatrixLit[52]*ydir[0]);
	Matrix[228] = MatrixLit[54]*zdir[2]*zdir[2];
	Matrix[229] = MatrixLit[54]*zdir[1]*zdir[2];
	Matrix[230] = MatrixLit[54]*zdir[0]*zdir[2];
	Matrix[231] = xdir[0]*(MatrixLit[55]*xdir[0] + MatrixLit[67]*ydir[0]) + ydir[0]*(MatrixLit[67]*xdir[0] + MatrixLit[66]*ydir[0]);
	Matrix[232] = MatrixLit[56]*xdir[0]*zdir[2] + MatrixLit[68]*ydir[0]*zdir[2];
	Matrix[233] = MatrixLit[56]*xdir[0]*zdir[1] + MatrixLit[68]*ydir[0]*zdir[1];
	Matrix[234] = MatrixLit[56]*xdir[0]*zdir[0] + MatrixLit[68]*ydir[0]*zdir[0];
	Matrix[235] = xdir[0]*(MatrixLit[58]*xdir[2] + MatrixLit[57]*ydir[2]) + ydir[0]*(MatrixLit[70]*xdir[2] + MatrixLit[69]*ydir[2]);
	Matrix[236] = xdir[0]*(MatrixLit[58]*xdir[1] + MatrixLit[57]*ydir[1]) + ydir[0]*(MatrixLit[70]*xdir[1] + MatrixLit[69]*ydir[1]);
	Matrix[237] = xdir[0]*(MatrixLit[58]*xdir[0] + MatrixLit[57]*ydir[0]) + ydir[0]*(MatrixLit[70]*xdir[0] + MatrixLit[69]*ydir[0]);
	Matrix[238] = MatrixLit[59]*xdir[0]*zdir[2] + MatrixLit[71]*ydir[0]*zdir[2];
	Matrix[239] = MatrixLit[59]*xdir[0]*zdir[1] + MatrixLit[71]*ydir[0]*zdir[1];
	Matrix[240] = MatrixLit[59]*xdir[0]*zdir[0] + MatrixLit[71]*ydir[0]*zdir[0];
	Matrix[241] = xdir[0]*(MatrixLit[61]*xdir[2] + MatrixLit[60]*ydir[2]) + ydir[0]*(MatrixLit[73]*xdir[2] + MatrixLit[72]*ydir[2]);
	Matrix[242] = xdir[0]*(MatrixLit[61]*xdir[1] + MatrixLit[60]*ydir[1]) + ydir[0]*(MatrixLit[73]*xdir[1] + MatrixLit[72]*ydir[1]);
	Matrix[243] = xdir[0]*(MatrixLit[61]*xdir[0] + MatrixLit[60]*ydir[0]) + ydir[0]*(MatrixLit[73]*xdir[0] + MatrixLit[72]*ydir[0]);
	Matrix[244] = MatrixLit[62]*xdir[0]*zdir[2] + MatrixLit[74]*ydir[0]*zdir[2];
	Matrix[245] = MatrixLit[62]*xdir[0]*zdir[1] + MatrixLit[74]*ydir[0]*zdir[1];
	Matrix[246] = MatrixLit[62]*xdir[0]*zdir[0] + MatrixLit[74]*ydir[0]*zdir[0];
	Matrix[247] = xdir[0]*(MatrixLit[64]*xdir[2] + MatrixLit[63]*ydir[2]) + ydir[0]*(MatrixLit[76]*xdir[2] + MatrixLit[75]*ydir[2]);
	Matrix[248] = xdir[0]*(MatrixLit[64]*xdir[1] + MatrixLit[63]*ydir[1]) + ydir[0]*(MatrixLit[76]*xdir[1] + MatrixLit[75]*ydir[1]);
	Matrix[249] = xdir[0]*(MatrixLit[64]*xdir[0] + MatrixLit[63]*ydir[0]) + ydir[0]*(MatrixLit[76]*xdir[0] + MatrixLit[75]*ydir[0]);
	Matrix[250] = MatrixLit[65]*xdir[0]*zdir[2] + MatrixLit[77]*ydir[0]*zdir[2];
	Matrix[251] = MatrixLit[65]*xdir[0]*zdir[1] + MatrixLit[77]*ydir[0]*zdir[1];
	Matrix[252] = MatrixLit[65]*xdir[0]*zdir[0] + MatrixLit[77]*ydir[0]*zdir[0];
	Matrix[253] = xdir[1]*(MatrixLit[55]*xdir[1] + MatrixLit[67]*ydir[1]) + ydir[1]*(MatrixLit[67]*xdir[1] + MatrixLit[66]*ydir[1]);
	Matrix[254] = xdir[1]*(MatrixLit[55]*xdir[0] + MatrixLit[67]*ydir[0]) + ydir[1]*(MatrixLit[67]*xdir[0] + MatrixLit[66]*ydir[0]);
	Matrix[255] = MatrixLit[56]*xdir[1]*zdir[2] + MatrixLit[68]*ydir[1]*zdir[2];
	Matrix[256] = MatrixLit[56]*xdir[1]*zdir[1] + MatrixLit[68]*ydir[1]*zdir[1];
	Matrix[257] = MatrixLit[56]*xdir[1]*zdir[0] + MatrixLit[68]*ydir[1]*zdir[0];
	Matrix[258] = xdir[1]*(MatrixLit[58]*xdir[2] + MatrixLit[57]*ydir[2]) + ydir[1]*(MatrixLit[70]*xdir[2] + MatrixLit[69]*ydir[2]);
	Matrix[259] = xdir[1]*(MatrixLit[58]*xdir[1] + MatrixLit[57]*ydir[1]) + ydir[1]*(MatrixLit[70]*xdir[1] + MatrixLit[69]*ydir[1]);
	Matrix[260] = xdir[1]*(MatrixLit[58]*xdir[0] + MatrixLit[57]*ydir[0]) + ydir[1]*(MatrixLit[70]*xdir[0] + MatrixLit[69]*ydir[0]);
	Matrix[261] = MatrixLit[59]*xdir[1]*zdir[2] + MatrixLit[71]*ydir[1]*zdir[2];
	Matrix[262] = MatrixLit[59]*xdir[1]*zdir[1] + MatrixLit[71]*ydir[1]*zdir[1];
	Matrix[263] = MatrixLit[59]*xdir[1]*zdir[0] + MatrixLit[71]*ydir[1]*zdir[0];
	Matrix[264] = xdir[1]*(MatrixLit[61]*xdir[2] + MatrixLit[60]*ydir[2]) + ydir[1]*(MatrixLit[73]*xdir[2] + MatrixLit[72]*ydir[2]);
	Matrix[265] = xdir[1]*(MatrixLit[61]*xdir[1] + MatrixLit[60]*ydir[1]) + ydir[1]*(MatrixLit[73]*xdir[1] + MatrixLit[72]*ydir[1]);
	Matrix[266] = xdir[1]*(MatrixLit[61]*xdir[0] + MatrixLit[60]*ydir[0]) + ydir[1]*(MatrixLit[73]*xdir[0] + MatrixLit[72]*ydir[0]);
	Matrix[267] = MatrixLit[62]*xdir[1]*zdir[2] + MatrixLit[74]*ydir[1]*zdir[2];
	Matrix[268] = MatrixLit[62]*xdir[1]*zdir[1] + MatrixLit[74]*ydir[1]*zdir[1];
	Matrix[269] = MatrixLit[62]*xdir[1]*zdir[0] + MatrixLit[74]*ydir[1]*zdir[0];
	Matrix[270] = xdir[1]*(MatrixLit[64]*xdir[2] + MatrixLit[63]*ydir[2]) + ydir[1]*(MatrixLit[76]*xdir[2] + MatrixLit[75]*ydir[2]);
	Matrix[271] = xdir[1]*(MatrixLit[64]*xdir[1] + MatrixLit[63]*ydir[1]) + ydir[1]*(MatrixLit[76]*xdir[1] + MatrixLit[75]*ydir[1]);
	Matrix[272] = xdir[1]*(MatrixLit[64]*xdir[0] + MatrixLit[63]*ydir[0]) + ydir[1]*(MatrixLit[76]*xdir[0] + MatrixLit[75]*ydir[0]);
	Matrix[273] = MatrixLit[65]*xdir[1]*zdir[2] + MatrixLit[77]*ydir[1]*zdir[2];
	Matrix[274] = MatrixLit[65]*xdir[1]*zdir[1] + MatrixLit[77]*ydir[1]*zdir[1];
	Matrix[275] = MatrixLit[65]*xdir[1]*zdir[0] + MatrixLit[77]*ydir[1]*zdir[0];
	Matrix[276] = xdir[2]*(MatrixLit[55]*xdir[2] + MatrixLit[67]*ydir[2]) + ydir[2]*(MatrixLit[67]*xdir[2] + MatrixLit[66]*ydir[2]);
	Matrix[277] = xdir[2]*(MatrixLit[55]*xdir[1] + MatrixLit[67]*ydir[1]) + ydir[2]*(MatrixLit[67]*xdir[1] + MatrixLit[66]*ydir[1]);
	Matrix[278] = xdir[2]*(MatrixLit[55]*xdir[0] + MatrixLit[67]*ydir[0]) + ydir[2]*(MatrixLit[67]*xdir[0] + MatrixLit[66]*ydir[0]);
	Matrix[279] = MatrixLit[56]*xdir[2]*zdir[2] + MatrixLit[68]*ydir[2]*zdir[2];
	Matrix[280] = MatrixLit[56]*xdir[2]*zdir[1] + MatrixLit[68]*ydir[2]*zdir[1];
	Matrix[281] = MatrixLit[56]*xdir[2]*zdir[0] + MatrixLit[68]*ydir[2]*zdir[0];
	Matrix[282] = xdir[2]*(MatrixLit[58]*xdir[2] + MatrixLit[57]*ydir[2]) + ydir[2]*(MatrixLit[70]*xdir[2] + MatrixLit[69]*ydir[2]);
	Matrix[283] = xdir[2]*(MatrixLit[58]*xdir[1] + MatrixLit[57]*ydir[1]) + ydir[2]*(MatrixLit[70]*xdir[1] + MatrixLit[69]*ydir[1]);
	Matrix[284] = xdir[2]*(MatrixLit[58]*xdir[0] + MatrixLit[57]*ydir[0]) + ydir[2]*(MatrixLit[70]*xdir[0] + MatrixLit[69]*ydir[0]);
	Matrix[285] = MatrixLit[59]*xdir[2]*zdir[2] + MatrixLit[71]*ydir[2]*zdir[2];
	Matrix[286] = MatrixLit[59]*xdir[2]*zdir[1] + MatrixLit[71]*ydir[2]*zdir[1];
	Matrix[287] = MatrixLit[59]*xdir[2]*zdir[0] + MatrixLit[71]*ydir[2]*zdir[0];
	Matrix[288] = xdir[2]*(MatrixLit[61]*xdir[2] + MatrixLit[60]*ydir[2]) + ydir[2]*(MatrixLit[73]*xdir[2] + MatrixLit[72]*ydir[2]);
	Matrix[289] = xdir[2]*(MatrixLit[61]*xdir[1] + MatrixLit[60]*ydir[1]) + ydir[2]*(MatrixLit[73]*xdir[1] + MatrixLit[72]*ydir[1]);
	Matrix[290] = xdir[2]*(MatrixLit[61]*xdir[0] + MatrixLit[60]*ydir[0]) + ydir[2]*(MatrixLit[73]*xdir[0] + MatrixLit[72]*ydir[0]);
	Matrix[291] = MatrixLit[62]*xdir[2]*zdir[2] + MatrixLit[74]*ydir[2]*zdir[2];
	Matrix[292] = MatrixLit[62]*xdir[2]*zdir[1] + MatrixLit[74]*ydir[2]*zdir[1];
	Matrix[293] = MatrixLit[62]*xdir[2]*zdir[0] + MatrixLit[74]*ydir[2]*zdir[0];
	Matrix[294] = xdir[2]*(MatrixLit[64]*xdir[2] + MatrixLit[63]*ydir[2]) + ydir[2]*(MatrixLit[76]*xdir[2] + MatrixLit[75]*ydir[2]);
	Matrix[295] = xdir[2]*(MatrixLit[64]*xdir[1] + MatrixLit[63]*ydir[1]) + ydir[2]*(MatrixLit[76]*xdir[1] + MatrixLit[75]*ydir[1]);
	Matrix[296] = xdir[2]*(MatrixLit[64]*xdir[0] + MatrixLit[63]*ydir[0]) + ydir[2]*(MatrixLit[76]*xdir[0] + MatrixLit[75]*ydir[0]);
	Matrix[297] = MatrixLit[65]*xdir[2]*zdir[2] + MatrixLit[77]*ydir[2]*zdir[2];
	Matrix[298] = MatrixLit[65]*xdir[2]*zdir[1] + MatrixLit[77]*ydir[2]*zdir[1];
	Matrix[299] = MatrixLit[65]*xdir[2]*zdir[0] + MatrixLit[77]*ydir[2]*zdir[0];

	double Matrix4Q[36];
	Matrix4Q[0] = k3 * (5.333333333333333/(a*a) - (1.0*(2.666666666666667*nu - 2.666666666666667))/(b*b));
	Matrix4Q[1] = k3 * (5.333333333333333/(b*b) - (2.666666666666667*(nu - 1.0))/(a*a));
	Matrix4Q[2] = k3 * ((2.0*(nu + 1.0))/(a*b));
	Matrix4Q[3] = k3 * (5.333333333333333/(a*a) - (1.0*(2.666666666666667*nu - 2.666666666666667))/(b*b));
	Matrix4Q[4] = k3 * (-(2.0*(3.0*nu - 1.0))/(a*b));
	Matrix4Q[5] = k3 * (- 5.333333333333333/(a*a) - (1.0*(1.333333333333333*nu - 1.333333333333333))/(b*b));
	Matrix4Q[6] = k3 * (5.333333333333333/(b*b) - (2.666666666666667*(nu - 1.0))/(a*a));
	Matrix4Q[7] = k3 * (-(2.0*(nu + 1.0))/(a*b));
	Matrix4Q[8] = k3 * ((2.666666666666667*(nu - 1.0))/(a*a) + 2.666666666666667/(b*b));
	Matrix4Q[9] = k3 * ((2.0*(3.0*nu - 1.0))/(a*b));
	Matrix4Q[10] = k3 * (5.333333333333333/(a*a) - (1.0*(2.666666666666667*nu - 2.666666666666667))/(b*b));
	Matrix4Q[11] = k3 * (-(2.0*(3.0*nu - 1.0))/(a*b));
	Matrix4Q[12] = k3 * (2.666666666666667/(a*a) + (2.666666666666667*nu - 2.666666666666667)/(b*b));
	Matrix4Q[13] = k3 * (-(2.0*(nu + 1.0))/(a*b));
	Matrix4Q[14] = k3 * ((1.333333333333333*nu - 1.333333333333333)/(b*b) - 2.666666666666667/(a*a));
	Matrix4Q[15] = k3 * (5.333333333333333/(b*b) - (2.666666666666667*(nu - 1.0))/(a*a));
	Matrix4Q[16] = k3 * ((2.0*(nu + 1.0))/(a*b));
	Matrix4Q[17] = k3 * (- 5.333333333333333/(b*b) - (1.0*(1.333333333333333*nu - 1.333333333333333))/(a*a));
	Matrix4Q[18] = k3 * ((2.0*(3.0*nu - 1.0))/(a*b));
	Matrix4Q[19] = k3 * ((1.333333333333333*nu - 1.333333333333333)/(a*a) - 2.666666666666667/(b*b));
	Matrix4Q[20] = k3 * (-(2.0*(nu + 1.0))/(a*b));
	Matrix4Q[21] = k3 * (5.333333333333333/(a*a) - (1.0*(2.666666666666667*nu - 2.666666666666667))/(b*b));
	Matrix4Q[22] = k3 * (-(2.0*(3.0*nu - 1.0))/(a*b));
	Matrix4Q[23] = k3 * (- 5.333333333333333/(a*a) - (1.0*(1.333333333333333*nu - 1.333333333333333))/(b*b));
	Matrix4Q[24] = k3 * ((2.0*(nu + 1.0))/(a*b));
	Matrix4Q[25] = k3 * ((1.333333333333333*nu - 1.333333333333333)/(b*b) - 2.666666666666667/(a*a));
	Matrix4Q[26] = k3 * ((2.0*(3.0*nu - 1.0))/(a*b));
	Matrix4Q[27] = k3 * (2.666666666666667/(a*a) + (2.666666666666667*nu - 2.666666666666667)/(b*b));
	Matrix4Q[28] = k3 * (5.333333333333333/(b*b) - (2.666666666666667*(nu - 1.0))/(a*a));
	Matrix4Q[29] = k3 * (-(2.0*(nu + 1.0))/(a*b));
	Matrix4Q[30] = k3 * ((2.666666666666667*(nu - 1.0))/(a*a) + 2.666666666666667/(b*b));
	Matrix4Q[31] = k3 * ((2.0*(3.0*nu - 1.0))/(a*b));
	Matrix4Q[32] = k3 * ((1.333333333333333*nu - 1.333333333333333)/(a*a) - 2.666666666666667/(b*b));
	Matrix4Q[33] = k3 * ((2.0*(nu + 1.0))/(a*b));
	Matrix4Q[34] = k3 * (- 5.333333333333333/(b*b) - (1.0*(1.333333333333333*nu - 1.333333333333333))/(a*a));
	Matrix4Q[35] = k3 * (-(2.0*(3.0*nu - 1.0))/(a*b));
#ifdef _DEBUG_
    for (unsigned i = 0; i < 36; ++i)
    {
        cout << "Matrix4Q[" << i << "] = " << Matrix4Q[i] << endl;
    }
#endif
	Matrix[0] += xdir[0]*(Matrix4Q[0]*xdir[0] + Matrix4Q[2]*ydir[0]) + ydir[0]*(Matrix4Q[2]*xdir[0] + Matrix4Q[1]*ydir[0]);
	Matrix[1] += xdir[1]*(Matrix4Q[0]*xdir[1] + Matrix4Q[2]*ydir[1]) + ydir[1]*(Matrix4Q[2]*xdir[1] + Matrix4Q[1]*ydir[1]);
	Matrix[2] += xdir[1]*(Matrix4Q[0]*xdir[0] + Matrix4Q[2]*ydir[0]) + ydir[1]*(Matrix4Q[2]*xdir[0] + Matrix4Q[1]*ydir[0]);
	Matrix[3] += xdir[2]*(Matrix4Q[0]*xdir[2] + Matrix4Q[2]*ydir[2]) + ydir[2]*(Matrix4Q[2]*xdir[2] + Matrix4Q[1]*ydir[2]);
	Matrix[4] += xdir[2]*(Matrix4Q[0]*xdir[1] + Matrix4Q[2]*ydir[1]) + ydir[2]*(Matrix4Q[2]*xdir[1] + Matrix4Q[1]*ydir[1]);
	Matrix[5] += xdir[2]*(Matrix4Q[0]*xdir[0] + Matrix4Q[2]*ydir[0]) + ydir[2]*(Matrix4Q[2]*xdir[0] + Matrix4Q[1]*ydir[0]);
	Matrix[21] += xdir[0]*(Matrix4Q[3]*xdir[0] + Matrix4Q[7]*ydir[0]) + ydir[0]*(Matrix4Q[7]*xdir[0] + Matrix4Q[6]*ydir[0]);
	Matrix[25] += xdir[0]*(Matrix4Q[5]*xdir[2] + Matrix4Q[4]*ydir[2]) + ydir[0]*(Matrix4Q[9]*xdir[2] + Matrix4Q[8]*ydir[2]);
	Matrix[26] += xdir[0]*(Matrix4Q[5]*xdir[1] + Matrix4Q[4]*ydir[1]) + ydir[0]*(Matrix4Q[9]*xdir[1] + Matrix4Q[8]*ydir[1]);
	Matrix[27] += xdir[0]*(Matrix4Q[5]*xdir[0] + Matrix4Q[4]*ydir[0]) + ydir[0]*(Matrix4Q[9]*xdir[0] + Matrix4Q[8]*ydir[0]);
	Matrix[28] += xdir[1]*(Matrix4Q[3]*xdir[1] + Matrix4Q[7]*ydir[1]) + ydir[1]*(Matrix4Q[7]*xdir[1] + Matrix4Q[6]*ydir[1]);
	Matrix[29] += xdir[1]*(Matrix4Q[3]*xdir[0] + Matrix4Q[7]*ydir[0]) + ydir[1]*(Matrix4Q[7]*xdir[0] + Matrix4Q[6]*ydir[0]);
	Matrix[33] += xdir[1]*(Matrix4Q[5]*xdir[2] + Matrix4Q[4]*ydir[2]) + ydir[1]*(Matrix4Q[9]*xdir[2] + Matrix4Q[8]*ydir[2]);
	Matrix[34] += xdir[1]*(Matrix4Q[5]*xdir[1] + Matrix4Q[4]*ydir[1]) + ydir[1]*(Matrix4Q[9]*xdir[1] + Matrix4Q[8]*ydir[1]);
	Matrix[35] += xdir[1]*(Matrix4Q[5]*xdir[0] + Matrix4Q[4]*ydir[0]) + ydir[1]*(Matrix4Q[9]*xdir[0] + Matrix4Q[8]*ydir[0]);
	Matrix[36] += xdir[2]*(Matrix4Q[3]*xdir[2] + Matrix4Q[7]*ydir[2]) + ydir[2]*(Matrix4Q[7]*xdir[2] + Matrix4Q[6]*ydir[2]);
	Matrix[37] += xdir[2]*(Matrix4Q[3]*xdir[1] + Matrix4Q[7]*ydir[1]) + ydir[2]*(Matrix4Q[7]*xdir[1] + Matrix4Q[6]*ydir[1]);
	Matrix[38] += xdir[2]*(Matrix4Q[3]*xdir[0] + Matrix4Q[7]*ydir[0]) + ydir[2]*(Matrix4Q[7]*xdir[0] + Matrix4Q[6]*ydir[0]);
	Matrix[42] += xdir[2]*(Matrix4Q[5]*xdir[2] + Matrix4Q[4]*ydir[2]) + ydir[2]*(Matrix4Q[9]*xdir[2] + Matrix4Q[8]*ydir[2]);
	Matrix[43] += xdir[2]*(Matrix4Q[5]*xdir[1] + Matrix4Q[4]*ydir[1]) + ydir[2]*(Matrix4Q[9]*xdir[1] + Matrix4Q[8]*ydir[1]);
	Matrix[44] += xdir[2]*(Matrix4Q[5]*xdir[0] + Matrix4Q[4]*ydir[0]) + ydir[2]*(Matrix4Q[9]*xdir[0] + Matrix4Q[8]*ydir[0]);
	Matrix[78] += xdir[0]*(Matrix4Q[10]*xdir[0] + Matrix4Q[16]*ydir[0]) + ydir[0]*(Matrix4Q[16]*xdir[0] + Matrix4Q[15]*ydir[0]);
	Matrix[82] += xdir[0]*(Matrix4Q[12]*xdir[2] + Matrix4Q[11]*ydir[2]) + ydir[0]*(Matrix4Q[18]*xdir[2] + Matrix4Q[17]*ydir[2]);
	Matrix[83] += xdir[0]*(Matrix4Q[12]*xdir[1] + Matrix4Q[11]*ydir[1]) + ydir[0]*(Matrix4Q[18]*xdir[1] + Matrix4Q[17]*ydir[1]);
	Matrix[84] += xdir[0]*(Matrix4Q[12]*xdir[0] + Matrix4Q[11]*ydir[0]) + ydir[0]*(Matrix4Q[18]*xdir[0] + Matrix4Q[17]*ydir[0]);
	Matrix[88] += xdir[0]*(Matrix4Q[14]*xdir[2] + Matrix4Q[13]*ydir[2]) + ydir[0]*(Matrix4Q[20]*xdir[2] + Matrix4Q[19]*ydir[2]);
	Matrix[89] += xdir[0]*(Matrix4Q[14]*xdir[1] + Matrix4Q[13]*ydir[1]) + ydir[0]*(Matrix4Q[20]*xdir[1] + Matrix4Q[19]*ydir[1]);
	Matrix[90] += xdir[0]*(Matrix4Q[14]*xdir[0] + Matrix4Q[13]*ydir[0]) + ydir[0]*(Matrix4Q[20]*xdir[0] + Matrix4Q[19]*ydir[0]);
	Matrix[91] += xdir[1]*(Matrix4Q[10]*xdir[1] + Matrix4Q[16]*ydir[1]) + ydir[1]*(Matrix4Q[16]*xdir[1] + Matrix4Q[15]*ydir[1]);
	Matrix[92] += xdir[1]*(Matrix4Q[10]*xdir[0] + Matrix4Q[16]*ydir[0]) + ydir[1]*(Matrix4Q[16]*xdir[0] + Matrix4Q[15]*ydir[0]);
	Matrix[96] += xdir[1]*(Matrix4Q[12]*xdir[2] + Matrix4Q[11]*ydir[2]) + ydir[1]*(Matrix4Q[18]*xdir[2] + Matrix4Q[17]*ydir[2]);
	Matrix[97] += xdir[1]*(Matrix4Q[12]*xdir[1] + Matrix4Q[11]*ydir[1]) + ydir[1]*(Matrix4Q[18]*xdir[1] + Matrix4Q[17]*ydir[1]);
	Matrix[98] += xdir[1]*(Matrix4Q[12]*xdir[0] + Matrix4Q[11]*ydir[0]) + ydir[1]*(Matrix4Q[18]*xdir[0] + Matrix4Q[17]*ydir[0]);
	Matrix[102] += xdir[1]*(Matrix4Q[14]*xdir[2] + Matrix4Q[13]*ydir[2]) + ydir[1]*(Matrix4Q[20]*xdir[2] + Matrix4Q[19]*ydir[2]);
	Matrix[103] += xdir[1]*(Matrix4Q[14]*xdir[1] + Matrix4Q[13]*ydir[1]) + ydir[1]*(Matrix4Q[20]*xdir[1] + Matrix4Q[19]*ydir[1]);
	Matrix[104] += xdir[1]*(Matrix4Q[14]*xdir[0] + Matrix4Q[13]*ydir[0]) + ydir[1]*(Matrix4Q[20]*xdir[0] + Matrix4Q[19]*ydir[0]);
	Matrix[105] += xdir[2]*(Matrix4Q[10]*xdir[2] + Matrix4Q[16]*ydir[2]) + ydir[2]*(Matrix4Q[16]*xdir[2] + Matrix4Q[15]*ydir[2]);
	Matrix[106] += xdir[2]*(Matrix4Q[10]*xdir[1] + Matrix4Q[16]*ydir[1]) + ydir[2]*(Matrix4Q[16]*xdir[1] + Matrix4Q[15]*ydir[1]);
	Matrix[107] += xdir[2]*(Matrix4Q[10]*xdir[0] + Matrix4Q[16]*ydir[0]) + ydir[2]*(Matrix4Q[16]*xdir[0] + Matrix4Q[15]*ydir[0]);
	Matrix[111] += xdir[2]*(Matrix4Q[12]*xdir[2] + Matrix4Q[11]*ydir[2]) + ydir[2]*(Matrix4Q[18]*xdir[2] + Matrix4Q[17]*ydir[2]);
	Matrix[112] += xdir[2]*(Matrix4Q[12]*xdir[1] + Matrix4Q[11]*ydir[1]) + ydir[2]*(Matrix4Q[18]*xdir[1] + Matrix4Q[17]*ydir[1]);
	Matrix[113] += xdir[2]*(Matrix4Q[12]*xdir[0] + Matrix4Q[11]*ydir[0]) + ydir[2]*(Matrix4Q[18]*xdir[0] + Matrix4Q[17]*ydir[0]);
	Matrix[117] += xdir[2]*(Matrix4Q[14]*xdir[2] + Matrix4Q[13]*ydir[2]) + ydir[2]*(Matrix4Q[20]*xdir[2] + Matrix4Q[19]*ydir[2]);
	Matrix[118] += xdir[2]*(Matrix4Q[14]*xdir[1] + Matrix4Q[13]*ydir[1]) + ydir[2]*(Matrix4Q[20]*xdir[1] + Matrix4Q[19]*ydir[1]);
	Matrix[119] += xdir[2]*(Matrix4Q[14]*xdir[0] + Matrix4Q[13]*ydir[0]) + ydir[2]*(Matrix4Q[20]*xdir[0] + Matrix4Q[19]*ydir[0]);
	Matrix[171] += xdir[0]*(Matrix4Q[21]*xdir[0] + Matrix4Q[29]*ydir[0]) + ydir[0]*(Matrix4Q[29]*xdir[0] + Matrix4Q[28]*ydir[0]);
	Matrix[175] += xdir[0]*(Matrix4Q[23]*xdir[2] + Matrix4Q[22]*ydir[2]) + ydir[0]*(Matrix4Q[31]*xdir[2] + Matrix4Q[30]*ydir[2]);
	Matrix[176] += xdir[0]*(Matrix4Q[23]*xdir[1] + Matrix4Q[22]*ydir[1]) + ydir[0]*(Matrix4Q[31]*xdir[1] + Matrix4Q[30]*ydir[1]);
	Matrix[177] += xdir[0]*(Matrix4Q[23]*xdir[0] + Matrix4Q[22]*ydir[0]) + ydir[0]*(Matrix4Q[31]*xdir[0] + Matrix4Q[30]*ydir[0]);
	Matrix[181] += xdir[0]*(Matrix4Q[25]*xdir[2] + Matrix4Q[24]*ydir[2]) + ydir[0]*(Matrix4Q[33]*xdir[2] + Matrix4Q[32]*ydir[2]);
	Matrix[182] += xdir[0]*(Matrix4Q[25]*xdir[1] + Matrix4Q[24]*ydir[1]) + ydir[0]*(Matrix4Q[33]*xdir[1] + Matrix4Q[32]*ydir[1]);
	Matrix[183] += xdir[0]*(Matrix4Q[25]*xdir[0] + Matrix4Q[24]*ydir[0]) + ydir[0]*(Matrix4Q[33]*xdir[0] + Matrix4Q[32]*ydir[0]);
	Matrix[187] += xdir[0]*(Matrix4Q[27]*xdir[2] + Matrix4Q[26]*ydir[2]) + ydir[0]*(Matrix4Q[35]*xdir[2] + Matrix4Q[34]*ydir[2]);
	Matrix[188] += xdir[0]*(Matrix4Q[27]*xdir[1] + Matrix4Q[26]*ydir[1]) + ydir[0]*(Matrix4Q[35]*xdir[1] + Matrix4Q[34]*ydir[1]);
	Matrix[189] += xdir[0]*(Matrix4Q[27]*xdir[0] + Matrix4Q[26]*ydir[0]) + ydir[0]*(Matrix4Q[35]*xdir[0] + Matrix4Q[34]*ydir[0]);
	Matrix[190] += xdir[1]*(Matrix4Q[21]*xdir[1] + Matrix4Q[29]*ydir[1]) + ydir[1]*(Matrix4Q[29]*xdir[1] + Matrix4Q[28]*ydir[1]);
	Matrix[191] += xdir[1]*(Matrix4Q[21]*xdir[0] + Matrix4Q[29]*ydir[0]) + ydir[1]*(Matrix4Q[29]*xdir[0] + Matrix4Q[28]*ydir[0]);
	Matrix[195] += xdir[1]*(Matrix4Q[23]*xdir[2] + Matrix4Q[22]*ydir[2]) + ydir[1]*(Matrix4Q[31]*xdir[2] + Matrix4Q[30]*ydir[2]);
	Matrix[196] += xdir[1]*(Matrix4Q[23]*xdir[1] + Matrix4Q[22]*ydir[1]) + ydir[1]*(Matrix4Q[31]*xdir[1] + Matrix4Q[30]*ydir[1]);
	Matrix[197] += xdir[1]*(Matrix4Q[23]*xdir[0] + Matrix4Q[22]*ydir[0]) + ydir[1]*(Matrix4Q[31]*xdir[0] + Matrix4Q[30]*ydir[0]);
	Matrix[201] += xdir[1]*(Matrix4Q[25]*xdir[2] + Matrix4Q[24]*ydir[2]) + ydir[1]*(Matrix4Q[33]*xdir[2] + Matrix4Q[32]*ydir[2]);
	Matrix[202] += xdir[1]*(Matrix4Q[25]*xdir[1] + Matrix4Q[24]*ydir[1]) + ydir[1]*(Matrix4Q[33]*xdir[1] + Matrix4Q[32]*ydir[1]);
	Matrix[203] += xdir[1]*(Matrix4Q[25]*xdir[0] + Matrix4Q[24]*ydir[0]) + ydir[1]*(Matrix4Q[33]*xdir[0] + Matrix4Q[32]*ydir[0]);
	Matrix[207] += xdir[1]*(Matrix4Q[27]*xdir[2] + Matrix4Q[26]*ydir[2]) + ydir[1]*(Matrix4Q[35]*xdir[2] + Matrix4Q[34]*ydir[2]);
	Matrix[208] += xdir[1]*(Matrix4Q[27]*xdir[1] + Matrix4Q[26]*ydir[1]) + ydir[1]*(Matrix4Q[35]*xdir[1] + Matrix4Q[34]*ydir[1]);
	Matrix[209] += xdir[1]*(Matrix4Q[27]*xdir[0] + Matrix4Q[26]*ydir[0]) + ydir[1]*(Matrix4Q[35]*xdir[0] + Matrix4Q[34]*ydir[0]);
	Matrix[210] += xdir[2]*(Matrix4Q[21]*xdir[2] + Matrix4Q[29]*ydir[2]) + ydir[2]*(Matrix4Q[29]*xdir[2] + Matrix4Q[28]*ydir[2]);
	Matrix[211] += xdir[2]*(Matrix4Q[21]*xdir[1] + Matrix4Q[29]*ydir[1]) + ydir[2]*(Matrix4Q[29]*xdir[1] + Matrix4Q[28]*ydir[1]);
	Matrix[212] += xdir[2]*(Matrix4Q[21]*xdir[0] + Matrix4Q[29]*ydir[0]) + ydir[2]*(Matrix4Q[29]*xdir[0] + Matrix4Q[28]*ydir[0]);
	Matrix[216] += xdir[2]*(Matrix4Q[23]*xdir[2] + Matrix4Q[22]*ydir[2]) + ydir[2]*(Matrix4Q[31]*xdir[2] + Matrix4Q[30]*ydir[2]);
	Matrix[217] += xdir[2]*(Matrix4Q[23]*xdir[1] + Matrix4Q[22]*ydir[1]) + ydir[2]*(Matrix4Q[31]*xdir[1] + Matrix4Q[30]*ydir[1]);
	Matrix[218] += xdir[2]*(Matrix4Q[23]*xdir[0] + Matrix4Q[22]*ydir[0]) + ydir[2]*(Matrix4Q[31]*xdir[0] + Matrix4Q[30]*ydir[0]);
	Matrix[222] += xdir[2]*(Matrix4Q[25]*xdir[2] + Matrix4Q[24]*ydir[2]) + ydir[2]*(Matrix4Q[33]*xdir[2] + Matrix4Q[32]*ydir[2]);
	Matrix[223] += xdir[2]*(Matrix4Q[25]*xdir[1] + Matrix4Q[24]*ydir[1]) + ydir[2]*(Matrix4Q[33]*xdir[1] + Matrix4Q[32]*ydir[1]);
	Matrix[224] += xdir[2]*(Matrix4Q[25]*xdir[0] + Matrix4Q[24]*ydir[0]) + ydir[2]*(Matrix4Q[33]*xdir[0] + Matrix4Q[32]*ydir[0]);
	Matrix[228] += xdir[2]*(Matrix4Q[27]*xdir[2] + Matrix4Q[26]*ydir[2]) + ydir[2]*(Matrix4Q[35]*xdir[2] + Matrix4Q[34]*ydir[2]);
	Matrix[229] += xdir[2]*(Matrix4Q[27]*xdir[1] + Matrix4Q[26]*ydir[1]) + ydir[2]*(Matrix4Q[35]*xdir[1] + Matrix4Q[34]*ydir[1]);
	Matrix[230] += xdir[2]*(Matrix4Q[27]*xdir[0] + Matrix4Q[26]*ydir[0]) + ydir[2]*(Matrix4Q[35]*xdir[0] + Matrix4Q[34]*ydir[0]);
}

void CShell::ElementStress(double *stress, double *Displacement)
{
}

void CShell::ElementStress(double *stress, double *Displacement, double *position)
{
	    CShellMaterial* material =
        static_cast<CShellMaterial*>(ElementMaterial_); // Pointer to material of the element

    double xdir[3];
    double ydir[3];
    double zdir[3];
    xdir[0] = (nodes_[1]->XYZ[0] - nodes_[0]->XYZ[0]);
    xdir[1] = (nodes_[1]->XYZ[1] - nodes_[0]->XYZ[1]);
    xdir[2] = (nodes_[1]->XYZ[2] - nodes_[0]->XYZ[2]);
    ydir[0] = (nodes_[3]->XYZ[0] - nodes_[0]->XYZ[0]);
    ydir[1] = (nodes_[3]->XYZ[1] - nodes_[0]->XYZ[1]);
    ydir[2] = (nodes_[3]->XYZ[2] - nodes_[0]->XYZ[2]);
    double LX2 = xdir[0] * xdir[0] + xdir[1] * xdir[1] + xdir[2] * xdir[2];
    double LX = sqrt(LX2);
    double LY2 = ydir[0] * ydir[0] + ydir[1] * ydir[1] + ydir[2] * ydir[2];
    double LY = sqrt(LY2);
    xdir[0] = xdir[0] / LX;
    xdir[1] = xdir[1] / LX;
    xdir[2] = xdir[2] / LX;
    ydir[0] = ydir[0] / LY;
    ydir[1] = ydir[1] / LY;
    ydir[2] = ydir[2] / LY;
    zdir[0] = xdir[1] * ydir[2] - xdir[2] * ydir[1];
    zdir[1] = xdir[2] * ydir[0] - xdir[0] * ydir[2];
    zdir[2] = xdir[0] * ydir[1] - xdir[1] * ydir[0];

    double xpsi = LX / 2;
    double yeta = LY / 2;

    double truedisp[24];
    double dis[12];      // displacement of nodes
    double dis_inner[8]; // displacement in the plane
    for (unsigned i = 0; i <= 23; i++)
    {
        if (LocationMatrix_[i])
            truedisp[i] = Displacement[LocationMatrix_[i] - 1];
        else
            truedisp[i] = 0.0;
    };
#ifdef _DEBUG_
    for (unsigned int i = 0; i <= 23; i++)
    {
        cout << "truedisp" << i << '@' << truedisp[i] << endl;
    }
#endif
    for (unsigned int i = 0; i < 4; i++)
    {
        dis[3 * i] = truedisp[6 * i] * zdir[0] + truedisp[6 * i + 1] * zdir[1] +
                     truedisp[6 * i + 2] * zdir[2];
        dis[3 * i + 1] = truedisp[6 * i + 3] * xdir[0] + truedisp[6 * i + 4] * xdir[1] +
                         truedisp[6 * i + 5] * xdir[2];
        dis[3 * i + 2] = truedisp[6 * i + 3] * ydir[0] + truedisp[6 * i + 4] * ydir[1] +
                         truedisp[6 * i + 5] * ydir[2];
        dis_inner[2 * i] = truedisp[6 * i] * xdir[0] + truedisp[6 * i + 1] * xdir[1] +
                           truedisp[6 * i + 2] * xdir[2];
        dis_inner[2 * i + 1] = truedisp[6 * i] * ydir[0] + truedisp[6 * i + 1] * ydir[1] +
                           truedisp[6 * i + 2] * ydir[2];
    }

    double nu = material->nu;
    double Jacobian = xpsi * yeta;
    const double k = material->E * material->h * 0.5 / (1 - nu * nu);
    double k2 = material->E / (1 - nu * nu);
    double psix = yeta / Jacobian;
    double etay = xpsi / Jacobian;

    /*well it's just too complex a set of formulas...*/
    stress[0] =
        dis[0] * (psix * psix * 0.6830127018922193 + nu * etay * etay * 0.6830127018922193) +
        dis[1] * (psix * psix * 0.0000000000000000 + nu * etay * etay * 1.0773502691896257) +
        dis[2] * (psix * psix * -1.0773502691896257 + nu * etay * etay * 0.0000000000000000) +
        dis[3] * (psix * psix * -0.6830127018922193 + nu * etay * etay * 0.1830127018922193) +
        dis[4] * (psix * psix * 0.0000000000000000 + nu * etay * etay * 0.2886751345948129) +
        dis[5] * (psix * psix * -0.2886751345948129 + nu * etay * etay * 0.0000000000000000) +
        dis[6] * (psix * psix * -0.1830127018922193 + nu * etay * etay * -0.1830127018922193) +
        dis[7] * (psix * psix * 0.0000000000000000 + nu * etay * etay * 0.0773502691896258) +
        dis[8] * (psix * psix * -0.0773502691896258 + nu * etay * etay * 0.0000000000000000) +
        dis[9] * (psix * psix * 0.1830127018922193 + nu * etay * etay * -0.6830127018922193) +
        dis[10] * (psix * psix * 0.0000000000000000 + nu * etay * etay * 0.2886751345948129) +
        dis[11] * (psix * psix * -0.2886751345948129 + nu * etay * etay * 0.0000000000000000);
    stress[1] =
        dis[0] * (nu * psix * psix * 0.6830127018922193 + etay * etay * 0.6830127018922193) +
        dis[1] * (nu * psix * psix * 0.0000000000000000 + etay * etay * 1.0773502691896257) +
        dis[2] * (nu * psix * psix * -1.0773502691896257 + etay * etay * 0.0000000000000000) +
        dis[3] * (nu * psix * psix * -0.6830127018922193 + etay * etay * 0.1830127018922193) +
        dis[4] * (nu * psix * psix * 0.0000000000000000 + etay * etay * 0.2886751345948129) +
        dis[5] * (nu * psix * psix * -0.2886751345948129 + etay * etay * 0.0000000000000000) +
        dis[6] * (nu * psix * psix * -0.1830127018922193 + etay * etay * -0.1830127018922193) +
        dis[7] * (nu * psix * psix * 0.0000000000000000 + etay * etay * 0.0773502691896258) +
        dis[8] * (nu * psix * psix * -0.0773502691896258 + etay * etay * 0.0000000000000000) +
        dis[9] * (nu * psix * psix * 0.1830127018922193 + etay * etay * -0.6830127018922193) +
        dis[10] * (nu * psix * psix * 0.0000000000000000 + etay * etay * 0.2886751345948129) +
        dis[11] * (nu * psix * psix * -0.2886751345948129 + etay * etay * 0.0000000000000000);
    stress[2] = dis[0] * (+psix * etay * (1 - nu) * 0.5 * -0.5000000000000000) +
                dis[1] * (+psix * etay * (1 - nu) * 0.5 * 0.2886751345948129) +
                dis[2] * (+psix * etay * (1 - nu) * 0.5 * -0.2886751345948129) +
                dis[3] * (+psix * etay * (1 - nu) * 0.5 * 0.5000000000000000) +
                dis[4] * (+psix * etay * (1 - nu) * 0.5 * -0.2886751345948129) +
                dis[5] * (+psix * etay * (1 - nu) * 0.5 * 0.2886751345948129) +
                dis[6] * (+psix * etay * (1 - nu) * 0.5 * -0.5000000000000000) +
                dis[7] * (+psix * etay * (1 - nu) * 0.5 * 0.2886751345948129) +
                dis[8] * (+psix * etay * (1 - nu) * 0.5 * -0.2886751345948129) +
                dis[9] * (+psix * etay * (1 - nu) * 0.5 * 0.5000000000000000) +
                dis[10] * (+psix * etay * (1 - nu) * 0.5 * -0.2886751345948129) +
                dis[11] * (+psix * etay * (1 - nu) * 0.5 * 0.2886751345948129);
    stress[3] =
        dis[0] * (psix * psix * -0.6830127018922193 + nu * etay * etay * 0.1830127018922193) +
        dis[1] * (psix * psix * 0.0000000000000000 + nu * etay * etay * 0.2886751345948129) +
        dis[2] * (psix * psix * 0.2886751345948129 + nu * etay * etay * 0.0000000000000000) +
        dis[3] * (psix * psix * 0.6830127018922193 + nu * etay * etay * 0.6830127018922193) +
        dis[4] * (psix * psix * 0.0000000000000000 + nu * etay * etay * 1.0773502691896257) +
        dis[5] * (psix * psix * 1.0773502691896257 + nu * etay * etay * 0.0000000000000000) +
        dis[6] * (psix * psix * 0.1830127018922193 + nu * etay * etay * -0.6830127018922193) +
        dis[7] * (psix * psix * 0.0000000000000000 + nu * etay * etay * 0.2886751345948129) +
        dis[8] * (psix * psix * 0.2886751345948129 + nu * etay * etay * 0.0000000000000000) +
        dis[9] * (psix * psix * -0.1830127018922193 + nu * etay * etay * -0.1830127018922193) +
        dis[10] * (psix * psix * 0.0000000000000000 + nu * etay * etay * 0.0773502691896258) +
        dis[11] * (psix * psix * 0.0773502691896258 + nu * etay * etay * 0.0000000000000000);
    stress[4] =
        dis[0] * (nu * psix * psix * -0.6830127018922193 + etay * etay * 0.1830127018922193) +
        dis[1] * (nu * psix * psix * 0.0000000000000000 + etay * etay * 0.2886751345948129) +
        dis[2] * (nu * psix * psix * 0.2886751345948129 + etay * etay * 0.0000000000000000) +
        dis[3] * (nu * psix * psix * 0.6830127018922193 + etay * etay * 0.6830127018922193) +
        dis[4] * (nu * psix * psix * 0.0000000000000000 + etay * etay * 1.0773502691896257) +
        dis[5] * (nu * psix * psix * 1.0773502691896257 + etay * etay * 0.0000000000000000) +
        dis[6] * (nu * psix * psix * 0.1830127018922193 + etay * etay * -0.6830127018922193) +
        dis[7] * (nu * psix * psix * 0.0000000000000000 + etay * etay * 0.2886751345948129) +
        dis[8] * (nu * psix * psix * 0.2886751345948129 + etay * etay * 0.0000000000000000) +
        dis[9] * (nu * psix * psix * -0.1830127018922193 + etay * etay * -0.1830127018922193) +
        dis[10] * (nu * psix * psix * 0.0000000000000000 + etay * etay * 0.0773502691896258) +
        dis[11] * (nu * psix * psix * 0.0773502691896258 + etay * etay * 0.0000000000000000);
    stress[5] = dis[0] * (+psix * etay * (1 - nu) * 0.5 * -0.5000000000000000) +
                dis[1] * (+psix * etay * (1 - nu) * 0.5 * 0.2886751345948129) +
                dis[2] * (+psix * etay * (1 - nu) * 0.5 * 0.2886751345948129) +
                dis[3] * (+psix * etay * (1 - nu) * 0.5 * 0.5000000000000000) +
                dis[4] * (+psix * etay * (1 - nu) * 0.5 * -0.2886751345948129) +
                dis[5] * (+psix * etay * (1 - nu) * 0.5 * -0.2886751345948129) +
                dis[6] * (+psix * etay * (1 - nu) * 0.5 * -0.5000000000000000) +
                dis[7] * (+psix * etay * (1 - nu) * 0.5 * 0.2886751345948129) +
                dis[8] * (+psix * etay * (1 - nu) * 0.5 * 0.2886751345948129) +
                dis[9] * (+psix * etay * (1 - nu) * 0.5 * 0.5000000000000000) +
                dis[10] * (+psix * etay * (1 - nu) * 0.5 * -0.2886751345948129) +
                dis[11] * (+psix * etay * (1 - nu) * 0.5 * -0.2886751345948129);
    stress[6] =
        dis[0] * (psix * psix * -0.1830127018922193 + nu * etay * etay * -0.1830127018922193) +
        dis[1] * (psix * psix * 0.0000000000000000 + nu * etay * etay * -0.0773502691896258) +
        dis[2] * (psix * psix * 0.0773502691896258 + nu * etay * etay * 0.0000000000000000) +
        dis[3] * (psix * psix * 0.1830127018922193 + nu * etay * etay * -0.6830127018922193) +
        dis[4] * (psix * psix * 0.0000000000000000 + nu * etay * etay * -0.2886751345948129) +
        dis[5] * (psix * psix * 0.2886751345948129 + nu * etay * etay * 0.0000000000000000) +
        dis[6] * (psix * psix * 0.6830127018922193 + nu * etay * etay * 0.6830127018922193) +
        dis[7] * (psix * psix * 0.0000000000000000 + nu * etay * etay * -1.0773502691896257) +
        dis[8] * (psix * psix * 1.0773502691896257 + nu * etay * etay * 0.0000000000000000) +
        dis[9] * (psix * psix * -0.6830127018922193 + nu * etay * etay * 0.1830127018922193) +
        dis[10] * (psix * psix * 0.0000000000000000 + nu * etay * etay * -0.2886751345948129) +
        dis[11] * (psix * psix * 0.2886751345948129 + nu * etay * etay * 0.0000000000000000);
    stress[7] =
        dis[0] * (nu * psix * psix * -0.1830127018922193 + etay * etay * -0.1830127018922193) +
        dis[1] * (nu * psix * psix * 0.0000000000000000 + etay * etay * -0.0773502691896258) +
        dis[2] * (nu * psix * psix * 0.0773502691896258 + etay * etay * 0.0000000000000000) +
        dis[3] * (nu * psix * psix * 0.1830127018922193 + etay * etay * -0.6830127018922193) +
        dis[4] * (nu * psix * psix * 0.0000000000000000 + etay * etay * -0.2886751345948129) +
        dis[5] * (nu * psix * psix * 0.2886751345948129 + etay * etay * 0.0000000000000000) +
        dis[6] * (nu * psix * psix * 0.6830127018922193 + etay * etay * 0.6830127018922193) +
        dis[7] * (nu * psix * psix * 0.0000000000000000 + etay * etay * -1.0773502691896257) +
        dis[8] * (nu * psix * psix * 1.0773502691896257 + etay * etay * 0.0000000000000000) +
        dis[9] * (nu * psix * psix * -0.6830127018922193 + etay * etay * 0.1830127018922193) +
        dis[10] * (nu * psix * psix * 0.0000000000000000 + etay * etay * -0.2886751345948129) +
        dis[11] * (nu * psix * psix * 0.2886751345948129 + etay * etay * 0.0000000000000000);
    stress[8] = dis[0] * (+psix * etay * (1 - nu) * 0.5 * -0.5000000000000000) +
                dis[1] * (+psix * etay * (1 - nu) * 0.5 * -0.2886751345948129) +
                dis[2] * (+psix * etay * (1 - nu) * 0.5 * 0.2886751345948129) +
                dis[3] * (+psix * etay * (1 - nu) * 0.5 * 0.5000000000000000) +
                dis[4] * (+psix * etay * (1 - nu) * 0.5 * 0.2886751345948129) +
                dis[5] * (+psix * etay * (1 - nu) * 0.5 * -0.2886751345948129) +
                dis[6] * (+psix * etay * (1 - nu) * 0.5 * -0.5000000000000000) +
                dis[7] * (+psix * etay * (1 - nu) * 0.5 * -0.2886751345948129) +
                dis[8] * (+psix * etay * (1 - nu) * 0.5 * 0.2886751345948129) +
                dis[9] * (+psix * etay * (1 - nu) * 0.5 * 0.5000000000000000) +
                dis[10] * (+psix * etay * (1 - nu) * 0.5 * 0.2886751345948129) +
                dis[11] * (+psix * etay * (1 - nu) * 0.5 * -0.2886751345948129);
    stress[9] =
        dis[0] * (psix * psix * 0.1830127018922193 + nu * etay * etay * -0.6830127018922193) +
        dis[1] * (psix * psix * 0.0000000000000000 + nu * etay * etay * -0.2886751345948129) +
        dis[2] * (psix * psix * -0.2886751345948129 + nu * etay * etay * 0.0000000000000000) +
        dis[3] * (psix * psix * -0.1830127018922193 + nu * etay * etay * -0.1830127018922193) +
        dis[4] * (psix * psix * 0.0000000000000000 + nu * etay * etay * -0.0773502691896258) +
        dis[5] * (psix * psix * -0.0773502691896258 + nu * etay * etay * 0.0000000000000000) +
        dis[6] * (psix * psix * -0.6830127018922193 + nu * etay * etay * 0.1830127018922193) +
        dis[7] * (psix * psix * 0.0000000000000000 + nu * etay * etay * -0.2886751345948129) +
        dis[8] * (psix * psix * -0.2886751345948129 + nu * etay * etay * 0.0000000000000000) +
        dis[9] * (psix * psix * 0.6830127018922193 + nu * etay * etay * 0.6830127018922193) +
        dis[10] * (psix * psix * 0.0000000000000000 + nu * etay * etay * -1.0773502691896257) +
        dis[11] * (psix * psix * -1.0773502691896257 + nu * etay * etay * 0.0000000000000000);
    stress[10] =
        dis[0] * (nu * psix * psix * 0.1830127018922193 + etay * etay * -0.6830127018922193) +
        dis[1] * (nu * psix * psix * 0.0000000000000000 + etay * etay * -0.2886751345948129) +
        dis[2] * (nu * psix * psix * -0.2886751345948129 + etay * etay * 0.0000000000000000) +
        dis[3] * (nu * psix * psix * -0.1830127018922193 + etay * etay * -0.1830127018922193) +
        dis[4] * (nu * psix * psix * 0.0000000000000000 + etay * etay * -0.0773502691896258) +
        dis[5] * (nu * psix * psix * -0.0773502691896258 + etay * etay * 0.0000000000000000) +
        dis[6] * (nu * psix * psix * -0.6830127018922193 + etay * etay * 0.1830127018922193) +
        dis[7] * (nu * psix * psix * 0.0000000000000000 + etay * etay * -0.2886751345948129) +
        dis[8] * (nu * psix * psix * -0.2886751345948129 + etay * etay * 0.0000000000000000) +
        dis[9] * (nu * psix * psix * 0.6830127018922193 + etay * etay * 0.6830127018922193) +
        dis[10] * (nu * psix * psix * 0.0000000000000000 + etay * etay * -1.0773502691896257) +
        dis[11] * (nu * psix * psix * -1.0773502691896257 + etay * etay * 0.0000000000000000);
    stress[11] = dis[0] * (+psix * etay * (1 - nu) * 0.5 * -0.5000000000000000) +
                 dis[1] * (+psix * etay * (1 - nu) * 0.5 * -0.2886751345948129) +
                 dis[2] * (+psix * etay * (1 - nu) * 0.5 * -0.2886751345948129) +
                 dis[3] * (+psix * etay * (1 - nu) * 0.5 * 0.5000000000000000) +
                 dis[4] * (+psix * etay * (1 - nu) * 0.5 * 0.2886751345948129) +
                 dis[5] * (+psix * etay * (1 - nu) * 0.5 * 0.2886751345948129) +
                 dis[6] * (+psix * etay * (1 - nu) * 0.5 * -0.5000000000000000) +
                 dis[7] * (+psix * etay * (1 - nu) * 0.5 * -0.2886751345948129) +
                 dis[8] * (+psix * etay * (1 - nu) * 0.5 * -0.2886751345948129) +
                 dis[9] * (+psix * etay * (1 - nu) * 0.5 * 0.5000000000000000) +
                 dis[10] * (+psix * etay * (1 - nu) * 0.5 * 0.2886751345948129) +
                 dis[11] * (+psix * etay * (1 - nu) * 0.5 * 0.2886751345948129);
    for (unsigned int i = 0; i < 11; ++i)
    {
        stress[i] = stress[i] * k;
    }

    // Here a transit to 3d is needed.
    double xmid =
        (nodes_[0]->XYZ[0] + nodes_[1]->XYZ[0] + nodes_[2]->XYZ[0] + nodes_[3]->XYZ[0]) * 0.25;
    double ymid =
        (nodes_[0]->XYZ[1] + nodes_[1]->XYZ[1] + nodes_[2]->XYZ[1] + nodes_[3]->XYZ[1]) * 0.25;
    double zmid =
        (nodes_[0]->XYZ[2] + nodes_[1]->XYZ[2] + nodes_[2]->XYZ[2] + nodes_[3]->XYZ[2]) * 0.25;
    position[0] = xmid + sqrt(1.0 / 3) * (-xpsi);
    position[1] = ymid + sqrt(1.0 / 3) * (-yeta);
    position[2] = zmid;
    position[3] = xmid + sqrt(1.0 / 3) * (+xpsi);
    position[4] = ymid + sqrt(1.0 / 3) * (-yeta);
    position[5] = zmid;
    position[6] = xmid + sqrt(1.0 / 3) * (+xpsi);
    position[7] = ymid + sqrt(1.0 / 3) * (yeta);
    position[8] = zmid;
    position[9] = xmid + sqrt(1.0 / 3) * (-xpsi);
    position[10] = ymid + sqrt(1.0 / 3) * (yeta);
    position[11] = zmid;
    stress[12] = (0.5 / LX * (-dis_inner[0] + dis_inner[2] + dis_inner[4] - dis_inner[6]) +
                  nu * 0.5 / LY * (-dis_inner[1] - dis_inner[3] + dis_inner[5] + dis_inner[7])) *
                 k2;
    stress[13] = (nu * 0.5 / LX * (-dis_inner[0] + dis_inner[2] + dis_inner[4] - dis_inner[6]) +
                  0.5 / LY * (-dis_inner[1] - dis_inner[3] + dis_inner[5] + dis_inner[7])) *
                 k2;
    stress[14] = k2 * (1 - nu) * 0.5 *
                 (0.5 / LX * (-dis_inner[1] + dis_inner[3] + dis_inner[5] - dis_inner[7]) +
                  0.5 / LY * (-dis_inner[0] - dis_inner[2] + dis_inner[4] + dis_inner[6]));
    position[12] = xmid;
    position[13] = ymid;
    position[14] = zmid;
}

void CShell::ElementStress(double *stress, double *Displacement, double *GaussPosition, double *GaussDisplacements, double *weights)
{
}

void CShell::ElementTangentStiffness(double *Matrix)
{
}

void CShell::ElementInternalForce(double *InternalForce, double *Displacement)
{
}

void CShell::ElementPostInfo(double *stress, double *Displacement, double *PrePositions, double *PostPositions)
{
}

void CShell::ElementCommitState()
{
}
