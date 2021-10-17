#include "World.h"
#include "Mesh.h"
#include "SolverPoisson.h"
#include <cmath>
void Gauss_Zeidel(const Array2D<double>& rho, Array2D<double>& phi,double& err, int color){

 long i,j;
    double value,value1;
    const double rdx = 1. / Dx;
    const double rdy = 1. / Dy;
    const long size_x = rho.size().x();
    const long size_y = rho.size().y();
        double w=1.05 ;
    //double w = 1.+2*((0.5*PI*Dr*Dr/size_z)*(0.5*PI*Dr*Dr/size_z) + (0.5*PI*Dz*Dz/size_r)*(0.5*PI*Dz*Dz/size_r))/(Dr*Dr+Dz*Dz);
    double k = 0.5/(Dx*Dx+Dy*Dy); 
    //double k0 = (4*Dz*Dz+2*Dr*Dr) / (Dr*Dr*Dz*Dz);
	
	//std::cout<<"w = "<< w  << " "<< ((0.5*PI*Dr*Dr/size_z)*(0.5*PI*Dr*Dr/size_z) + (0.5*PI*Dz*Dz/size_r)*(0.5*PI*Dz*Dz/size_r))/(Dr*Dr+Dz*Dz) <<"\n";
	
	    for(i = 1; i < size_x-1; ++i){
			for(j = 1; j < size_y-1; ++j){
				if ( (i+j)%2 != color) continue;
			    value = k*(  Dx * Dx * ( phi(i,j-1) + phi(i,j+1) )
			    		   + Dy * Dy * ( phi(i-1,j) + phi(i+1,j)) - Dx*Dx*Dy*Dy*rho(i,j)  );
			    value1 = (1-w) * phi(i,j) + w*value; 
			    err = std::max( fabs(value1-phi(i,j)), err );
			    phi(i,j)=value;

			}
	    }

}

void solver_Poisson(const Array2D<double>& rho, Array2D<double>& phi, const World& world){
    double eps = 3.7e-5;
    long i=0;
    double err=0;

    double maxerr=1.e9;
    double maxerr_prev = maxerr;
    int color = 0;
    while (maxerr > eps ){//&& (maxerr < maxerr_prev || i<10) ) {
    	err = 0;
    	i++;
	   maxerr_prev = maxerr;
	   Gauss_Zeidel(rho,phi,err,color);
	   color = 1 - color%2;

		maxerr = err;
		std::cout << "Error = "<< maxerr << "\n";
	}		
} 

