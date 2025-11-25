#include<iostream>
#include<iomanip>
#include<vector>
#include<fstream>
#include<cstdio>
#include<cstdlib>
#include<algorithm>
#include<string>
#include<cmath>
using namespace std;

// define biến
int ni,nj,ni1,ni2,ni3, ni4;
double L, L1, L2, L3, L4;
double d_eta,d_xi1,d_xi2,d_xi3,d_xi4;
double X[500][500] = {0}, Y[500][500] = {0};
double X1[500][500], Y1[500][500];
double X2[500][500], Y2[500][500];
double X3[500][500], Y3[500][500];
double X4[500][500], Y4[500][500];
double X_prev[500][500], Y_prev[500][500];
double alpha2, alpha3, H, H1; // save angles and height - specific values for block 2 and 3

// define hằng
#define pi 3.141592653

void newblock1();
void newblock2();
void newblock3();
void newblock4();
void equation4(); // nén biên 9k98l
void  equation5();
void gopblock();
void chiadeu();
void xuatData();
void exportDAT();
void Elliptic_Transformation();
void printARRAY();


int main()
{
    // define tham số
    ni = 200;
    ni1 = 50;
    ni2 = 51;
    ni3 = 51;
    ni4 = 51;
    nj = 50;
    alpha2 = 60;
    alpha3 = 45;
    H = 1;
    L1 = 1;
    H1 = 0.5;
    L2 = H1/tan(alpha2*pi/180);
    L3 = H1/tan(alpha3*pi/180);
    L4 = 1;
    L = L1+L2+L3+L4;

    // thiết lập hàm biến đổi
    newblock1();
    newblock2();
    newblock3();
    newblock4();
    gopblock();
    chiadeu();
    equation4();
    equation5();
    // Elliptic_Transformation();
    xuatData();
    exportDAT();
}

void equation5() // nén 2 biên Đ
{
    double eta0 = 0.5;
    double alpha = 4; // tăng alpha để nén càng nhiều tại biên
    d_eta = (double)1/(nj - 1);
    for(int i=1;i<=ni;i++)
    {
        for(int j=2;j<=nj-1;j++)
        {
            double eta = d_eta*(j-1);
            double d_y;
            if( eta > 0 && eta <= eta0 )
            {
			    double temp1 = exp(alpha * eta / eta0) - 1;
			    double temp2 = exp(alpha) - 1;
			    d_y = 1 * eta0 * temp1 / temp2;
            }
            else
            {
				double temp1 = exp(alpha * (1 - eta) / eta0) - 1;
				double temp2 = exp(alpha) - 1;
				d_y = 1 - 1*(1-eta0) * temp1 / temp2;
            }
            X[i][j] = (X[i][nj] - X[i][1])*d_y + X[i][1];
            Y[i][j] = (Y[i][nj] - Y[i][1])*d_y + Y[i][1];
        }
    }
}

void equation4() // nén giữa Đ
{
    double eta0 = 0.5;
    double alpha = 4;
     d_eta = (double)1/(nj - 1);
    for(int i=1;i<=ni;i++)
    {
        for(int j=2;j<=nj-1;j++)
        {
            double eta = (double)d_eta*(j-1);
            double d_y;
            if( eta >= 0 && eta <= eta0 )
            {
                d_y = 1*eta0*( exp(alpha) - exp( alpha*(1-eta/eta0) ) )/( exp(alpha) - 1 );
            }
            else if ( eta > eta0 && eta < 1)
            {
                d_y = 1*eta0 + 1*(1-eta0)*( exp(alpha*(eta-eta0)/(1-eta0)) - 1 )/(exp(alpha) - 1);
            }

            X[i][j] = (X[i][nj] - X[i][1])*d_y + X[i][1];
            Y[i][j] = (Y[i][nj] - Y[i][1])*d_y + Y[i][1];
        }
    }
}

void newblock1()
{
	d_xi1=(double)1/(ni1 - 1);
	for (int i = 1; i <= ni1; i++)
    {      
        Y1[i][1] = 0;
        Y1[i][nj] = H;
        X1[i][1] = L1*d_xi1*(i-1);
        X1[i][nj] = X1[i][1];
    }
}

void newblock2()
{
	double d_xi2=(double)1/(ni2 - 1);
    for (int i = 1; i <= ni2; i++) {
		X2[i][1] = L1 + L2*d_xi2*(i-1);
		X2[i][nj] = X2[i][1];
        Y2[i][1]= L2*d_xi2*(i - 1)*tan(alpha2*pi/180);
        Y2[i][nj] = H;
    }
}

void newblock3()
{
    double d_xi3 = (double)1/(ni3-1);
    for (int i = 1; i <= ni3; ++i)
    {
        X3[i][1] = L1 + L2 + L3*d_xi3*(i-1);
        X3[i][nj] = X3[i][1];
        Y3[i][1] = L3*d_xi3*(ni3-i)*tan(alpha3*pi/180);
        Y3[i][nj] = H;
    }
}

void newblock4()
{
    d_xi4=(double)1/(ni4 - 1);
	for (int i = 1; i <= ni4; i++)
    {      
        Y4[i][1] = 0;
        Y4[i][nj] = H;
        X4[i][1] = L1+L2+L3+L4*d_xi4*(i-1);
        X4[i][nj] = X4[i][1];
    }
}

void gopblock()
{
    for (int i = 1; i <=ni1; i++) {
		for (int j = 1; j <= nj; j++) {
			X[i][j] = X1[i][j];
			Y[i][j] = Y1[i][j];
		}
	}
	for (int i = ni1; i <=ni1+ni2; i++) {
		for (int j = 1; j <= nj; j++) {
			X[i][j] = X2[i-ni1+1][j];
			Y[i][j] = Y2[i-ni1+1][j];
		}
	}
    for (int i = ni1+ni2; i <= ni1+ni2+ni3;i++)
    {
        for (int j = 1; j <= nj; j++)
        {
            
            X[i][j] = X3[i-ni1-ni2+1][j];
            Y[i][j] = Y3[i-ni1-ni2+1][j];
        }
    }
    for (int i = ni1+ni2+ni3; i <= ni;i++)
    {
        for (int j = 1; j <= nj; j++)
        {
            X[i][j] = X4[i-ni1-ni2-ni3+1][j];
            Y[i][j] = Y4[i-ni1-ni2-ni3+1][j];
        }
    }
}

void chiadeu()
{
    d_eta = (double)1/(nj - 1);
    for (int i = 1; i <= ni; i++)
	{
        for (int j = 2; j <= nj-1; j++)
        {
			double eta = (double)d_eta*(j - 1);
			double d_y = eta;
            X[i][j] = (X[i][nj] - X[i][1])*d_y + X[i][1];
			Y[i][j] = (Y[i][nj] - Y[i][1])*d_y + Y[i][1];
		}
    }
}

void Elliptic_Transformation()
{
   for(int i=1;i<=ni;i++)
    {
        for(int j=1;j<=nj;j++)
        {
            X_prev[i][j] = X[i][j];
            Y_prev[i][j] = Y[i][j];
        }
    }
    int count = 0;
    while(count <= 100)
    {
        for(int j=2;j<nj;j++)
        {
            for(int i=2;i<ni;i++)
            {
                double a1 = (X_prev[i][j+1] - X[i][j-1])/2;
                double a2 = (Y_prev[i][j+1] - Y[i][j-1])/2;
                double c1 = (X_prev[i+1][j] - X[i-1][j])/2;
                double c2 = (Y_prev[i+1][j] - Y[i-1][j])/2;

                double alpha_e = a1*a1 + a2*a2;
                double gamma_e = c1*c1 + c2*c2;
                double beta_e = a1*c1+ a2*c2;

                X[i][j] = (alpha_e*(X_prev[i + 1][j] + X[i - 1][j]) + gamma_e*(X_prev[i][j + 1] + X[i][j - 1]) - (beta_e/2)*(X_prev[i + 1][j + 1] + X[i - 1][j - 1] - X_prev[i - 1][j + 1] - X_prev[i + 1][j - 1]))/(2*(alpha_e + gamma_e));
				Y[i][j] = (alpha_e*(Y_prev[i + 1][j] + Y[i - 1][j]) + gamma_e*(Y_prev[i][j + 1] + Y[i][j - 1]) - (beta_e/2)*(Y_prev[i + 1][j + 1] + Y[i - 1][j - 1] - Y_prev[i - 1][j + 1] - Y_prev[i + 1][j - 1]))/(2*(alpha_e + gamma_e));

                X_prev[i][j] = X[i][j];
                Y_prev[i][j] = Y[i][j];
            }
        }
count++;
    }

}


void xuatData()
{
	ofstream outfile;
	outfile.open("VoNgocTuanKiet.tec");
	outfile << "VARIABLES = X Y" << endl;
	outfile << "ZONE I = " << ni << ", J = " << nj << ", F = POINT" << endl;

	for (int j = 1; j <= nj ; j++) {
		for (int i = 1; i <= ni; i++) {
			outfile << X[i][j] << '\t' << Y[i][j] << endl;
		}
	}

	outfile.close();
}
void exportDAT()
{
	ofstream outfiledat;
	outfiledat.open("VoNgocTuanKiet.dat");
	for (int j = 1; j <= nj; j++)
	{
		for (int i = 1; i <= ni; i++)
		{
			outfiledat << X[i][j] << "\t\t" << Y[i][j] <<endl;
		}
        outfiledat << "\n";
	}
	outfiledat.close();
}