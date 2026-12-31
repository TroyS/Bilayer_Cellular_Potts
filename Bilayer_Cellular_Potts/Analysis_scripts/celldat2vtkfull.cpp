//This will be used to convert .dat files for the two layer cell system to vtk files

#include <iostream>
#include <cstring>
#include <fstream>
#include <cmath>
#include <string>
#include <sstream>
#include <time.h>

using namespace std;

////////////////////////////////////////////////////////////



int main(int argc, char* argv[])
{

clock_t t1;
t1 = clock();

//string fa = argv[1];    //Name of output file

string f;

if (argc > 1 ) { f = argv[1]; }    //Name of  input file
if (argc == 1) {cout << "Enter the name of the input file without the .dat, " << endl; 

cin >> f; }


int istar, iend, freq, nfiles;


if (argc >4)
{ string inpu1 = argv[2]; string inpu2 = argv[3]; string inpu3 = argv[4];
 string inpu = inpu1 + " " + inpu2  + " " + inpu3;
istringstream iss (inpu); 
iss >>istar; iss >> iend; iss >>freq; }

if (argc < 5)
{
cout << "Enter the first index " << endl;

cin >> istar;

cout << "Enter the last index " << endl;

cin >> iend;

cout << "And enter the frequency " << endl;

cin >> freq;

}

nfiles = (iend-istar)/freq;


int i = 0, j = 0, k = 0, m = 0, a = 0, jj = 0, l,flines = 0, d = 6, d2 = 4, p;
int ts;
int nm;         //Total Number of Atoms
double dims[6];

int scal;

int scalars;

string line;
string info1, info2, info3, info4, info5, info6;
string wordsk;
string words[21];


string dat = ".dat";

//We check to see if the file exists

string infile = f+"_0"+dat;

if (!ifstream(infile.c_str()))
{
        cout << infile << endl;
        cout << "Could not find file." << endl;
        return 1;
}



ifstream fi(infile.c_str());

//        fi >> wordsk >> wordsk >> wordsk >> wordsk >> wordsk >> wordsk >> wordsk >> wordsk >> wordsk >> wordsk >> wordsk;
//        fi >> nm;

while(getline(fi,line)) {
        flines = flines + 1;
        }

fi.clear();

fi.close();
//fi.seekg(0,fi.beg);

l = flines-1;
int npoints = l/2, cnum1[npoints], cnum2[npoints], nx = sqrt(npoints), pt, pid, p1id, p2id, p3id, atm, perimatch;

double xval,yval,zval,vxval, vyval, vzval, xus, yus, zus, Act, time;
string xp, yp, zp;
int Peri,Bi,hc;

double xmin, ymin, zmin, xmax, ymax, zmax;



xmin = 0; ymin = 0; zmin = 0;

int type;


////////////////////
//We set up the grid

ifstream fi2(infile.c_str());

//Grab the header

fi2 >> words[0] >> words[1] >> words[2] >> words[3] >> words[4] >> words[5] >> words[6] >> words[7] >> words[8] >> words[9] >> words[10];

j = 0;
for (j = 0; j < l; j++) 
{

    fi2 >> pid >> type >> xval >> yval >> zval >> vxval >> vyval >> vzval >> Peri >> Bi >> Act;

	if (j < npoints) { cnum1[j] = type; }
	if (j >= npoints) { cnum2[j-npoints] = type; }

}


stringstream ss;
string lop;
string cfile2;
string cfilec;		//This will be for the positions/cell types
string cfilep;		//This will be for the perimeter view
string cfilea;		//This will be for the activity view
string cfiled;		//This will be for the edge match density 

int ssvo;

//cout << "Enter 1 for scaled, 2 for unscaled" << endl;

//cin >> scal;
//////////////////

string header = "# vtk DataFile Version 3.0\nVisualization file\nASCII\n \nDATASET POLYDATA\nPOINTS " + to_string(l) + " double\n";


string head2 = "\nPOINT_DATA " + to_string(l) + "\nSCALARS Type double 1\nLOOKUP_TABLE default\n"; 


string pos;	//Position
string cbody; //cell types
string perim; //Perimeter
string activ;	//activity
string edense;	//Edge match density


for (i=0; i < nfiles; i++)
{

ssvo = i*(int)freq;	
ss << ssvo;
lop = ss.str();
cfile2 = f + "_" + lop + dat;
ifstream ijk(cfile2.c_str());
if (!ifstream(cfile2.c_str()))
{
        cout << cfile2 << endl;
        cout << "Could not find file." << endl;
        return 1;
}




//if (i==0) {cout << cfile2 << endl;}


cfilec = f + "cell.vtk."+ lop;
cfilep = f + "peri.vtk." + lop;
cfilea = f + "act.vtk." + lop;
cfiled = f + "matcden.vtk." + lop;
ofstream fj1(cfilec.c_str());
ofstream fj2(cfilep.c_str());
ofstream fj3(cfilea.c_str());
ofstream fj4(cfiled.c_str());
//ofstream fk("sample.txt");

pos = "";
cbody = ""; //cell types
perim = ""; //Perimeter
activ = "";   //activity
edense = ""; //Edge match density

 
       ijk >> words[0] >> words[1] >> words[2] >> words[3] >> words[4] >> words[5] >> words[6] >> words[7] >> words[8] >> words[9] >> words[10];


//For vtk files we need to set up the header

/*
fj << "# vtk DataFile Version 3.0" << endl;
fj << "Visualization file" << endl;
fj << "ASCII" << endl; fj << endl;
fj << "DATASET POLYDATA" << endl;
fj << "POINTS       " << l << " double" << endl;
*/

j = 0;

	for (j = 0; j < l; j++) {

		ijk >> pid >> type >> xval >> yval >> zval >>
			vxval >> vyval >> vzval >> Peri >> Bi >> Act;

		xp = to_string(xval); yp = to_string(yval); zp =to_string(zval);

		perimatch = Peri + Bi;

		pos+= xp + " " + yp + " " + zp + "\n";

		cbody += to_string(type) + "\n";
		//perim += to_string(Peri) + "\n";
		perim += to_string(perimatch) + "\n";
		activ += to_string(Act) + "\n";
		edense += to_string(Bi) + "\n";
	
//		fj << xval << " " << yval << " " << zval << endl;

//		fk << type << endl;


		}


		fj1 << header << pos << head2 << cbody;
		fj2 << header << pos << head2 << perim;
		fj3 << header << pos << head2 << activ;
		fj4 << header << pos << head2 << edense;

//	fk.clear();
//	fk.close();

//	ifstream fk2("sample.txt");

/*
	fj << endl;
	fj << "POINT_DATA " << l << endl;
	fj <<"SCALARS Type double 1" << endl;
	fj << "LOOKUP_TABLE default" << endl;

	for (k = 0; k < l; k++)	{



		fk2 >> scalars;

		fj << scalars << endl;


		}


	fk2.clear();

	fk2.close();

*/

	fj1.clear();
	fj1.close();
	fj2.clear();
	fj2.close();
	fj3.clear();
	fj3.close();
	fj4.clear();
	fj4.close();


	ijk.clear();
	ijk.close();

	
	j = 0; k = 0;

	ss.str("");

}


t1 = clock()-t1;
cout << t1/(CLOCKS_PER_SEC) << " seconds. " << endl;


}		
	
