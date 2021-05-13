#include "Particles.h"
#include "Shape.h"

inline double layer_resumption_left( const Region& region){
	return Dx * (region.dampCells_d1[0] + 1);
}
inline double layer_resumption_right( const Region& region){
	return Dx * (region.numCells_d1 - region.dampCells_d1[1] - 1);
}

inline int iround(double x){
    if ( x < 0 ) x -= 0.5;
        else x += 0.5;
    return (int) x;
}

void CopyToBuf(const Particle& particleSource, Array<Particle>& ParticlesBuf, const Region& domain){
  Particle particle = particleSource;
  particle.set_global(domain);
  ParticlesBuf.push_back(particle);
}

void addFromBuf(Array<Particle>& particlesData,Array<Particle>& ParticlesBuf, const Region& domain){
  	Particle particle;
 	while( ParticlesBuf.size() > 0){
  	   	particle = ParticlesBuf.back();
  	   	ParticlesBuf.pop_back();
		particle.set_local(domain);
		particlesData.push_back(particle);
  }
}

/*

void CopyToBuf(Particle& particleSource, Array<Particle>& ParticlesBuf, const Region& region){
  Particle particle = particleSource;
  particle.placeInWorld(region);
  ParticlesBuf.add(particle);
}

void addFromBuf(Array<Particle>& particlesData,Array<Particle>& ParticlesBuf, const Region& domain){
  	Particle particle;
 	while( ParticlesBuf.size() > 0){
  	   	particle = ParticlesBuf.pop();
		particle.placeInRegion(domain);
		particlesData.add(particle);
  }
}*/


/*
void MPIExchangeParticles(Array<Particle>& ParticlesBufLeft, Array<Particle>& ParticlesBufRight, const MPI_Topology& MPIconf){
  const long maxSize = ParticlesBufLeft.capacity();
  static Array<Particle> RecvBufLeft(maxSize);
  static Array<Particle> RecvBufRight(maxSize);
  int left, right;
  int tag = 2;
  long k;
  long sizeParticleStruct = iround(sizeof(Particle) / sizeof(double));
  MPI_Status status;
  
  if (MPIconf.RankLine < MPIconf.SizeLine - 1)
    right = MPIconf.RankLine + 1;
  else
    right = 0;
  
  if (MPIconf.RankLine > 0)
    left = MPIconf.RankLine - 1;
  else
    left = MPIconf.SizeLine - 1;


  MPI_Sendrecv(&ParticlesBufLeft._size, 1, MPI_LONG, left, tag, 
                           &RecvBufRight._size, 1, MPI_LONG, right, tag, 
                           MPIconf.CommLine, &status);
  MPI_Sendrecv(&ParticlesBufRight._size, 1, MPI_LONG, right, tag, 
                           &RecvBufLeft._size, 1, MPI_LONG, left, tag, 
                           MPIconf.CommLine, &status);

  //MPI_Barrier(MPIconf.CommLine);
  MPI_Sendrecv(ParticlesBufLeft._data, (ParticlesBufLeft._size + 1) *  sizeParticleStruct, MPI_DOUBLE_PRECISION, left, tag, 
                           RecvBufRight._data, (RecvBufRight._size + 1) *  sizeParticleStruct, MPI_DOUBLE_PRECISION, right, tag, 
                           MPIconf.CommLine, &status);
  MPI_Sendrecv(ParticlesBufRight._data, (ParticlesBufRight._size + 1) *  sizeParticleStruct, MPI_DOUBLE_PRECISION, right, tag, 
                           RecvBufLeft._data, (RecvBufLeft._size + 1) *  sizeParticleStruct, MPI_DOUBLE_PRECISION, left, tag, 
                           MPIconf.CommLine, &status);
   // MPI_Barrier(MPIconf.CommLine);

  for(k = 0; k< RecvBufLeft.size(); k++){
   ParticlesBufLeft._data[k] = RecvBufLeft._data[k];
  }
   ParticlesBufLeft._size = RecvBufLeft._size;
   
   for(k = 0; k< RecvBufRight.size(); k++){
      ParticlesBufRight._data[k] = RecvBufRight._data[k]; 
  }
     ParticlesBufRight._size = RecvBufRight._size;

}*/

void MPIExchangeParticles(Array<Particle>& ParticlesBufLeft, Array<Particle>& ParticlesBufRight, const MPI_Topology& MPIconf){
  const long maxSize = ParticlesBufLeft.capacity();
  static Array<Particle> RecvBufLeft(maxSize);
  static Array<Particle> RecvBufRight(maxSize);
  long guestLeft, guestRight, sizeLeft,sizeRight;
  int tag = 2;
  long k;
  long sizeParticleStruct = iround(sizeof(Particle) / sizeof(double));
  MPI_Status status;
  
	auto right = MPIconf.next_line();
  
  	auto left = MPIconf.prev_line();


	sizeLeft = ParticlesBufLeft.size();
	sizeRight = ParticlesBufRight.size();

  MPI_Sendrecv(&sizeLeft, 1, MPI_LONG, left, tag, 
                           &guestRight, 1, MPI_LONG, right, tag, 
                           MPIconf.comm_line(), &status);
  MPI_Sendrecv(&sizeRight, 1, MPI_LONG, right, tag, 
                           &guestLeft, 1, MPI_LONG, left, tag, 
                           MPIconf.comm_line(), &status);

  //MPI_Barrier(MPIconf.CommLine);
  MPI_Sendrecv(&ParticlesBufLeft(0), (sizeLeft + 1) *  sizeParticleStruct, MPI_DOUBLE_PRECISION, left, tag, 
                           &RecvBufRight(0), (guestRight + 1) *  sizeParticleStruct, MPI_DOUBLE_PRECISION, right, tag, 
                           MPIconf.comm_line(), &status);
  MPI_Sendrecv(&ParticlesBufRight(0), (sizeRight + 1) *  sizeParticleStruct, MPI_DOUBLE_PRECISION, right, tag, 
                           &RecvBufLeft(0), (guestLeft + 1) *  sizeParticleStruct, MPI_DOUBLE_PRECISION, left, tag, 
                           MPIconf.comm_line(), &status);
   // MPI_Barrier(MPIconf.CommLine);
	ParticlesBufLeft.clear();
	ParticlesBufRight.clear();
  	
  	for(k = 0; k < guestLeft; ++k){
  		ParticlesBufLeft.push_back(RecvBufLeft(k) );
  	}
   
  	for(k = 0; k < guestRight; ++k){
      	ParticlesBufRight.push_back(RecvBufRight(k) ); 
  	}

}

void push(double2& POS, double3& PULS, long q, double mass, double mpw, const Array2D<double3>& fieldE, \
		   const Array2D<double3>& fieldB, Array2D<double3>& fieldJ){
  	constexpr auto SMAX = 2*SHAPE_SIZE;
	long xk, yk, n, m, indx, indy;
	double xx, yy, arg;
	double snm1,snm2,snm3,snm4,gama;
	double3 US,U1,U2,T,C;
	double xn, yn;
	double a,b,tokz;
	alignas(64) double sx[SMAX];
	alignas(64) double sy[SMAX];
	alignas(64) double sdx[SMAX];
	alignas(64) double sdy[SMAX];
	alignas(64) double sx_n[SMAX];
	alignas(64) double sy_n[SMAX];
	alignas(64) double jx[SMAX][SMAX];
	alignas(64) double jy[SMAX][SMAX];
	alignas(64) double jz[SMAX][SMAX];
	alignas(64) double3 E;
	alignas(64) double3 B;

	const double rdx = 1. / Dx;
	const double rdy = 1. / Dy;
	const double dtp = 0.5 * Dt;
	const double conx = 0.5 * Dx / Dt * mpw;
	const double cony = 0.5 * Dy / Dt * mpw;
			
	xx = POS.x() * rdx;
	yy = POS.y() * rdy;

	xk = long(xx);
	yk = long(yy);

	//if(ik<0 || jk < 0 || ik>NumCellsR || jk > NumCellsZ){
		//	cout << "err " << r << " " << z << " " << pr << " " << qDens << endl;  //indx=ik-1+n+dlinax;
		//	exit(66);
		//}
	
	for(n = 0; n < SMAX; ++n){
		arg = -xx + double(xk - CELLS_SHIFT + n);
		sx[n] = Shape(arg)/ Dx;
		sdx[n] = Shape(arg + 0.5)/ Dx;
		arg = -yy + double(yk - CELLS_SHIFT + n);
		sy[n] = Shape(arg)/ Dy;
		sdy[n] = Shape(arg + 0.5)/ Dy;
	}
		
	for(n = 0; n < SMAX; ++n){
			indx = xk + n;

		for(m = 0; m < SMAX; ++m){
			jx[n][m] = 0.;
			jy[n][m] = 0.;
			jz[n][m] = 0.;
			
			snm1 = sdx[n] * sy[m];
			snm4 = sx[n] * sy[m];
			snm2 = sx[n] * sdy[m];
			snm3 = sdx[n] * sdy[m];
			
			indy = yk - CELLS_SHIFT + m;
	
			E += Dx * Dy * (double3(snm1,snm2,snm4) * fieldE(indx,indy) );
			B += Dx * Dy * (double3(snm2,snm1,snm3) * fieldB(indx,indy) );

		}
	}

	U1 = PULS + q * dtp * E;
	a = q * dtp / sqrt(1. + dot(U1,U1) );
	T = a * B;
	b = 2. / (1. + dot(T,T) );
	C = b * T;
		
	US = U1 + cross(U1,T);
		
	U2 = U1 + cross(US,C);
		
	PULS = U2 + q * dtp * E;
		
	gama = 1. / sqrt(mass * mass + dot(PULS,PULS) );
			
	xn = POS.x() + Dt * PULS.x() * gama;
	yn = POS.y() + Dt * PULS.y() * gama;
	POS.x() = xn;
	POS.y() = yn;

	for(n = 0; n < SMAX; ++n){
		arg = -xn * rdx + double(xk - CELLS_SHIFT + n);
		sx_n[n] = Shape(arg)/ Dx;
		arg = -yn * rdy + double(yk - CELLS_SHIFT + n);
		sy_n[n] = Shape(arg)/ Dy;
	}

	tokz = PULS.z() * gama / 6. * mpw;

	for(n = 0; n < SMAX; ++n){
		indx = xk  + n;
		for(m = 0; m < SMAX; ++m){
		  
			if(n == 0) jx[n][m] = -q * conx * (sx_n[n] - sx[n]) * (sy_n[m] + sy[m]);
			if(n > 0 && n < SMAX-1) jx[n][m] = jx[n-1][m] - q * conx * (sx_n[n] - sx[n]) * (sy_n[m] + sy[m]);
			if(m == 0) jy[n][m] = -q * cony * (sx_n[n] + sx[n]) * (sy_n[m] - sy[m]);
			if(m > 0 && m < SMAX-1) jy[n][m] = jy[n][m-1] - q * cony * (sx_n[n] + sx[n]) * (sy_n[m] - sy[m]);
			if(n < SMAX-1 && m < SMAX-1) jz[n][m] = q * tokz * (sy_n[m] * (2*sx_n[n] + sx[n]) + sy[m] * (2 * sx[n] + sx_n[n]));
			
			indy = yk - CELLS_SHIFT + m;
			
			fieldJ(indx,indy) += double3(jx[n][m],jy[n][m],jz[n][m]);

		}
	}
		
}



void ParticlesArray::move(Mesh& mesh,long timestep){
	long k;
	double2 r;
	double3 p;
	Particle particle;
	bool in_area;
	bool lostXLeft, lostXRight, lostY;
	double layer;
	const long ParticlesBufSize = 2*MaxSizeOfParts / (_world.region.numCells_d1);
	static Array<Particle> ParticlesBufLeft(ParticlesBufSize);
	static Array<Particle> ParticlesBufRight(ParticlesBufSize);
	
	if (charge == 0) return;

	k=0;

	while (k < size() ) {
		r = particlesData(k).coord;
		p = particlesData(k).pulse;



		push(r,p, charge, mass(k), mpw(k), mesh.fieldE, mesh.fieldB, mesh.fieldJ);
		
		if( option.boundResumption == 1){

		  layer = layer_resumption_left(_world.region);
		  bool addFromLeft = _world.region.boundType_d1[0] == OPEN 
		  				&& particlesData(k).coord.x() <= layer && r.x() > layer;
		  layer = layer_resumption_right(_world.region);
		  bool addFromRight = _world.region.boundType_d1[1] == OPEN 
		  				&& particlesData(k).coord.x() >= layer && r.x() < layer;
		  
		  if (addFromLeft || addFromRight){
		    
		    particle = particlesData(k);
			particle.coord.x() = (addFromLeft ? r.x()-Dx : r.x()+Dx);
			particle.coord.y() = r.y();
			particle.pulse = double3(p.x(),Gauss(temperature), Gauss(temperature) );
			particlesData.push_back(particle);		    
			}
		}		
		
		particlesData(k).coord = r;
		particlesData(k).pulse = p;
		k++;
	}
	
	k=0;
	while (k < size()) {

		p = particlesData(k).pulse;
		r = particlesData(k).coord;
		
		lostXLeft = (r.x() < Dx * _world.region.dampCells_d1[0]);
		 
		lostXRight = (r.x() >= Dx*(_world.region.numCells_d1 - _world.region.dampCells_d1[1]));
		
		lostY = (r.y() <= 0. || r.y() >= Dy*_world.region.numCells_d2);
		
		in_area = ! (lostXLeft || lostXRight || lostY);
		
		if( in_area )  
		  ++k;
		else{
		  
		  
		  if(lostXLeft && _world.region.boundType_d1[0] == NEIGHBOUR){
		    CopyToBuf(particlesData(k),ParticlesBufLeft, _world.region);
		  }
		  if(lostXRight && _world.region.boundType_d1[1] == NEIGHBOUR){
		    CopyToBuf(particlesData(k),ParticlesBufRight, _world.region);
		  }
		  
		  particlesData.del(k);
		}
	}

	MPIExchangeParticles(ParticlesBufLeft, ParticlesBufRight,_world.MPIconf);

	addFromBuf(particlesData, ParticlesBufLeft, _world.region);
	addFromBuf(particlesData, ParticlesBufRight, _world.region);
	
}


void ParticlesArray::move_virt(Mesh& mesh,long timestep){
	long virt;
	double x, y, xL,xR;
	double2 r;
	double3 p;
	if(charge == 0) return;
	if ( _world.region.boundType_d1[0] != OPEN && _world.region.boundType_d1[1] != OPEN) return;
	  
	long k=0;
	

	while (k < particlesData.size() ) {
		virt = 0;
		x = particlesData(k).coord.x();
		xL = Dx*(_world.region.dampCells_d1[0]) ;
		xR = Dx*(_world.region.numCells_d1 - _world.region.dampCells_d1[1]);

		if(x < xL + 2.*Dx &&  _world.region.boundType_d1[0] == OPEN){
			x = x - 2*Dx;
			//z = 2*zL-z;
			virt = 1;
		}
		if(x > xR - 2.*Dx  &&  _world.region.boundType_d1[1] == OPEN){
			x = x + 2*Dx;
			//z = 2*zR -z;
			virt = 1;
		}
		
		if(virt != 0){
		
			y = particlesData(k).coord.y();
			p = particlesData(k).pulse;

		r = double2(x,y);	
		push(r, p, charge, mass(k), mpw(k), mesh.fieldE, mesh.fieldB, mesh.fieldJ);		
	}
		
		k++;
	}
}
