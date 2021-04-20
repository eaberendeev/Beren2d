#ifndef WORLD_H_
#define WORLD_H_
#include "Vec.h"
#include "const.h"
#include "defines.h"
#include <mpi.h>
#include <map>
#include <stdlib.h>
#include <stdio.h>
#include <math.h>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <sys/types.h>
#include <sys/stat.h>
#include <assert.h>

double Uniform01();
void SetRandSeed(int val);
double Gauss(double sigma);

template <typename T> 
int sign(T val) {
    return (T(0) < val) - (val < T(0));
}

struct Region {
    double dx, dy, dz;
    double origin;
    long numCells_d1;
    long numCells_d2;
    long nd1;
    long nd2;
    long2 nn;
    long dampCells_d1[2];
    long dampCellsForce_d1[2];
    long dampCells_d2;
    long boundType_d1[2], boundType_d2;
    bool in_region(double x) const{
        if ( x < origin || x >= origin + numCells_d1 * dx)
            return false;
  
        return true;
    }
    double2 get_coord_loc(const double2 &POS) const{
        double2 POS_loc = POS;
        POS_loc.x() -= origin;
        return POS_loc;
    }
    double2 get_coord_glob(const double2 &POS) const{
        double2 POS_glob = POS;
        POS_glob.x() += origin;
        return POS_glob;    
    }
    Region();
};

Region split_region(const Region& regionGlob, int rank, int splitSize);

class MPI_Topology{
public:
    int size() const{ return _size;}
    int rank() const{ return _rank;}
    int size_depth() const{ return _sizeDepth;}
    int size_line() const{ return _sizeLine;}
    int rank_depth() const{ return _rankDepth;}
    int rank_line() const{ return _rankLine;}
    int next_line() const{
        if( _rankLine != last_line() ) 
            return _rankLine + 1;
        else 
            return 0;
    }
    int prev_line() const{
        if( _rankLine != first_line() ) 
            return _rankLine - 1;
        else 
            return last_line();
    }
    int last_line() const {return _sizeLine - 1;}
    int first_line() const {return 0;}

    bool is_master() const {
        return _rank == 0;
    }
    bool is_master_depth() const{
        return _rankDepth == 0;
    }
    bool is_first_line() const{return rank_line() == first_line();}
    bool is_last_line() const{return rank_line() == last_line();}

    MPI_Comm comm_depth() const{ return _commDepth;}
    MPI_Comm comm_line() const{ return _commLine;}
    void set_topology();
    long accum_sum_line(long value) const;


protected:
    int _size, _rank;
    MPI_Comm _commDepth, _commLine;
    int _sizeDepth, _sizeLine, _rankDepth, _rankLine; 
};

struct World{
    World(const Region& regionGlob,const Region& regionSplit, const MPI_Topology& MPIconf): 
                                regionGlob(regionGlob),region(regionSplit),MPIconf(MPIconf){
    };
    Region regionGlob;
    Region region;
    MPI_Topology MPIconf;
    ~World(){
    }

};

/*
struct World{
    World(const Region& splitRegion, const MPI_Topology& _MPIconf);
    Region region;
    MPI_Topology MPIconf;

    Region regionGlob;
    double dt;
    long maxTime;
    void set_fields();
    void preparation(long timestep){
            fieldJ.clear();
            laser_source(timestep);
    }
    void laser_source(long timestep);

    void set_uniform_fields();
    double3 get_fieldE_in_pos(double2 r) const;
    double fields_calc_energy(const Array2D<double3>& field);
    void reduce_current();
	void exchange_fieldsE(Array2D<double3>& fieldE);
        void filter_fields(long timestep);
    double3 get_fieldE_in_cell(long i, long j)  const;
    double3 get_fieldB_in_cell(long i, long j)  const;
    ~World(){
    }

};
*/
#endif 
