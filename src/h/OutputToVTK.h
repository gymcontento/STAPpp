/******************************
 * Author: gymcontento herry996341591@gmail.com
 * Date: 2026-05-20 11:56:28
 * LastEditors: gymcontento herry996341591@gmail.com
 * LastEditTime: 2026-05-22 11:58:23
 * FilePath: \STAPpp\src\h\OutputToVTK.h
 * Description: 
 * 
 * Copyright (c) 2026 by ${git_name_email}, All Rights Reserved. 
 ******************************/
#pragma once

#include <fstream>
#include <iostream>
#include <string>
#include <algorithm>

using namespace std;

class OutputToVTK
{
private:

//!	File stream for output
	ofstream OutputFile;

//! Base filename for step-based VTK output
    string m_baseFilename;

protected:

//!	Constructor
	OutputToVTK(string FileName);

//!	Designed as a single instance class
	static OutputToVTK* _instance;

public:

//!	Return pointer to the output file stream
	ofstream* GetOutputFile() { return &OutputFile; }

//!	Return the single instance of the class
	static OutputToVTK* Instance(string FileName = " ");


//!	Output element stresses
	void OutputElementStress();

//! Output VTK file for a specific load step (nonlinear/plasticity analysis)
    void OutputStepVTK(unsigned int step);

//! Overload the operator <<
	template <typename T>
	OutputToVTK& operator<<(const T& item) 
	{
		OutputFile << item;
		return *this;
	}

	typedef std::basic_ostream<char, std::char_traits<char> > CharOstream;
	OutputToVTK& operator<<(CharOstream& (*op)(CharOstream&)) 
	{
		op(OutputFile);
		return *this;
	}
};