#include "Diagnostic.h"
#include <vector>

void Writer::diag_zond(long timestep){
  if (!_world.MPIconf.is_master_depth()) return;
  
  char filename[50];
  static FILE *fZond; 
  long n,i,j;
  double xx,yy;  
  int numZonds = zondX[0];
  double3 E,B;


  if (timestep == StartTimeStep){
    sprintf(filename, "./Fields/Zond%03d.dat",_world.MPIconf.rank_line() );
    fZond = fopen(filename, "w");
    fprintf(fZond, "%s ", "## timestep ");
    for (n = 0; n < numZonds; ++n){
      
      if( ! _world.region.in_region(zondX[n]) ) continue;
      xx = zondX[n] - Dx*DampCellsX_glob[0];
      yy = zondY[n];
      fprintf(fZond, "%s%g%s%g%s %s%g%s%g%s %s%g%s%g%s %s%g%s%g%s %s%g%s%g%s %s%g%s%g%s ", 
          "Ex(",xx,",",yy,")","Ey(",xx,",",yy,")","Ez(",xx,",",yy,")","Bx(",xx,",",yy,")","By(",xx,",",yy,")","Bz(",xx,",",yy,")"  );
    }
    fprintf(fZond, "\n");
  }
  
    fprintf(fZond, "%g ",Dt*timestep);
    
    for (n = 0; n < numZonds; ++n){
      if( ! _world.region.in_region(zondX[n]) ) continue;
      xx = zondX[n] -  _world.region.origin;
      yy = zondY[n];
      i = long(xx / Dx);
      j = long(yy / Dy);
      E = _mesh.get_fieldE_in_cell(i,j);
      B = _mesh.get_fieldB_in_cell(i,j);
      fprintf(fZond, "%g %g %g %g %g %g ",  E.x(), E.y(), E.z(), B.x(), B.y(), B.z() );
    }
    
    fprintf(fZond, "\n");
    if(  timestep % TimeStepDelayDiag1D == 0){
      fflush(fZond);
    }

}

static void write_zond_lineY_bin(const Array2D<double3>& fieldE, const Array2D<double3>& fieldB, long indy,
      const MPI_Topology& MPIconf, const Region& domain, MPI_File& fZondLine, long currentStep,long timestep){
    
    MPI_Status status;
    char filename[50];
    auto numCells = (domain.numCells_d1 - domain.dampCells_d1[0] - domain.dampCells_d1[1]) ;
    auto sizeData = 6*numCells;
    long indx;
    
    static float* floatData = new float[6*sizeData];
   

    if( timestep == StartTimeStep){
        sprintf(filename, "./Fields/ZondLineY_node%04d.bin",(int)indy);
        MPI_File_open(MPIconf.comm_line(), filename, MPI_MODE_CREATE|MPI_MODE_WRONLY, MPI_INFO_NULL, &fZondLine);
        float info = float(numCells* MPIconf.size_line() );
    
        if(MPIconf.is_first_line()){   
            MPI_File_write_at(fZondLine, 0, &info, 1, MPI_FLOAT, &status);
        }
    }

    for( auto i = 0; i < numCells; ++i){
        indx = i + domain.dampCells_d1[0];
        floatData[6 * i    ] = float(fieldE(indx,indy).x() );
        floatData[6 * i + 1] = float(fieldE(indx,indy).y() );
        floatData[6 * i + 2] = float(fieldE(indx,indy).z() );
        floatData[6 * i + 3] = float(fieldB(indx,indy).x() );
        floatData[6 * i + 4] = float(fieldB(indx,indy).y() );
        floatData[6 * i + 5] = float(fieldB(indx,indy).z() );
    }
  
    int startWrite = MPIconf.rank_line()*sizeData*sizeof(float) + sizeof(float);
  
    int sizeWrite = MPIconf.size_line()*sizeData*sizeof(float);
    
    startWrite += sizeWrite*currentStep;
    
    MPI_File_write_at(fZondLine, startWrite, floatData, sizeData, MPI_FLOAT, &status);
      
    //delete[] floatData;
}

void Writer::diag_zond_lineY_bin(const Array2D<double3>& fieldE, const Array2D<double3>& fieldB, long timestep){
  auto numZonds = zondLineY[0];
  if (!_world.MPIconf.is_master_depth() ||  numZonds <= 0) return;
  
  long indy;
  static std::vector<MPI_File> fZondLine;
  static std::vector<long> currentStep; 
  if( timestep == StartTimeStep){
    for (auto n = 0; n < numZonds; ++n ){
        MPI_File file;
        fZondLine.push_back(file);
        currentStep.push_back(0);
    }
  }
   
  for (auto n = 0; n < numZonds; ++n ){
    indy = long( zondLineY[n+1] / Dy);
    write_zond_lineY_bin(_mesh.fieldE, _mesh.fieldB, indy, _world.MPIconf, _world.region, fZondLine[n], currentStep[n],timestep);
    currentStep[n]++;
  }
  
}

static void write_zond_lineX_bin(const Array2D<double3>& fieldE, const Array2D<double3>& fieldB, long indx,
               const MPI_Topology& MPIconf, const Region& domain, MPI_File& fZondLine, long currentStep,long timestep){
    
    MPI_Status status;
    char filename[50];
    int numCells = (domain.numCells_d2 - 2*domain.dampCells_d2) ;
    auto sizeData = 6*numCells;
    long indy;
    std::cout<<sizeData<<"\n";
    static float* floatData = new float[sizeData];

    //static long currentStep = 0; 

    if( timestep == StartTimeStep){
        sprintf(filename, "./Fields/ZondLineX_node%04d.bin",(int)indx + int(domain.origin/Dx) );

        MPI_File_open(MPIconf.comm_line(), filename, MPI_MODE_CREATE|MPI_MODE_WRONLY, MPI_INFO_NULL, &fZondLine);
        float info = float(numCells);
    
        if(MPIconf.is_first_line()){   
            MPI_File_write_at(fZondLine, 0, &info, 1, MPI_FLOAT, &status);
        }
    }

    for( auto j = 0; j < numCells; ++j){
      indy = j+domain.dampCells_d2;
        floatData[6 * j    ] = float(fieldE(indx,indy).x() );
        floatData[6 * j + 1] = float(fieldE(indx,indy).y() );
        floatData[6 * j + 2] = float(fieldE(indx,indy).z() );
        floatData[6 * j + 3] = float(fieldB(indx,indy).x() );
        floatData[6 * j + 4] = float(fieldB(indx,indy).y() );
        floatData[6 * j + 5] = float(fieldB(indx,indy).z() );
    }
  
    int startWrite = MPIconf.rank_line()*sizeData*sizeof(float) + sizeof(float);
  
    int sizeWrite = MPIconf.size_line()*sizeData*sizeof(float);
    
    startWrite += sizeWrite*currentStep;

    MPI_File_write_at(fZondLine, startWrite ,floatData, sizeData, MPI_FLOAT, &status);
   // delete[] floatData;
}

void Writer::diag_zond_lineX_bin(const Array2D<double3>& fieldE, const Array2D<double3>& fieldB, long timestep){
  auto numZonds = zondLineX[0];
  if (! _world.MPIconf.is_master_depth() ||  numZonds <= 0) return;
  long indx;
  static MPI_File fZondLine[5];
  static long currentStep[5] = {0,0,0,0,0}; 

  assert (numZonds < 5 && "Number of files less then number of zonds!\n");
   
  for (auto n = 0; n < numZonds; ++n ){
    if( ! _world.region.in_region(zondLineX[n+1]) ) continue;
    indx = long( (zondLineX[n+1] -  _world.region.origin) / Dx);
    write_zond_lineX_bin(_mesh.fieldE, _mesh.fieldB, indx, _world.MPIconf, _world.region, fZondLine[n], currentStep[n],timestep);
    currentStep[n]++;
  }
  
}

void Writer::write_fields2D(const Array2D<double3>& fieldE, const Array2D<double3>& fieldB, const long& timestep){
    if (!_world.MPIconf.is_master_depth()) return;
    
    MPI_File fField2D;
    MPI_Status status;
    
    char filename[50];
    float info;
    long size_x = fieldE.size()(0) - ADD_NODES;
    long size_y = fieldE.size()(1);
    int sizeData = size_x *size_y;
    long sizeWriteField;
    float* floatData[6];

    for(auto i = 0; i<6; i++){
        floatData[i] = new float[size_x*size_y];
    }

    sprintf(filename, ".//Fields//Diag2D//Field2D%03ld",timestep / TimeStepDelayDiag2D);

    MPI_File_open(_world.MPIconf.comm_line(), filename, MPI_MODE_CREATE|MPI_MODE_WRONLY, MPI_INFO_NULL, &fField2D);

    for( auto i = 0; i < size_x; i++ ){
      for( auto j = 0; j < size_y; j++ ){
          floatData[0][i*size_y + j] = float(fieldE(i,j).x() );
          floatData[1][i*size_y + j] = float(fieldE(i,j).y() );
          floatData[2][i*size_y + j] = float(fieldE(i,j).z() );
          floatData[3][i*size_y + j] = float(fieldB(i,j).x() );
          floatData[4][i*size_y + j] = float(fieldB(i,j).y() );
          floatData[5][i*size_y + j] = float(fieldB(i,j).z() );
      }
    }
    
    auto sumSize_x = _world.MPIconf.accum_sum_line(size_x);
    
    long startWrite = sumSize_x * size_y * sizeof(float) + 2 * sizeof(float);

    if(_world.MPIconf.is_last_line()){
        info = float(sumSize_x + size_x);
        MPI_File_write_at(fField2D, 0, &info, 1, MPI_FLOAT, &status);
        info = float(size_y);
        MPI_File_write_at(fField2D, sizeof(float), &info, 1, MPI_FLOAT, &status);
        sizeWriteField = (sumSize_x + size_x) * size_y * sizeof(float);
    }
    

    MPI_Bcast(&sizeWriteField, 1, MPI_LONG, _world.MPIconf.last_line(), _world.MPIconf.comm_line() );

    //int startWrite = _world.MPIconf.rank_line()*(PlasmaCellsX_glob/_world.MPIconf.size_line())*size_y*sizeof(float) + 2*sizeof(float);
    
    //if(!_world.MPIconf.is_first_line() ){ 
    //  startWrite += DampCellsX_glob[0] * size_y * sizeof(float);
    //}
//    int sizeWrite = (PlasmaCellsX_glob + DampCellsX_glob[0] + DampCellsX_glob[1])*size_y*sizeof(float);
    //int sizeWrite = (PlasmaCellsX_glob + DampCellsX_glob[0] + DampCellsX_glob[1])*size_y*sizeof(float);
    
    for(auto i = 0; i<6; ++i){
        MPI_File_write_at(fField2D, startWrite + sizeWriteField*i,floatData[i], sizeData, MPI_FLOAT, &status);
    }
    
    MPI_File_close(&fField2D);
    
    for(auto i = 0; i<6; i++){
        delete[] floatData[i];
    }

}
void Writer::write_fields2D(const Array2D<double3>& fieldE, const Array2D<double3>& fieldB, const Array2D<double3>& fieldJ,  const long& timestep){
    if (!_world.MPIconf.is_master_depth()) return;
    
    MPI_File fField2D;
    MPI_Status status;
    
    char filename[50];
    float info;
    long size_x = fieldE.size()(0) - ADD_NODES;
    long size_y = fieldE.size()(1);
    int sizeData = size_x *size_y;
    long sizeWriteField;
    float* floatData[9];

    for(auto i = 0; i<9; i++){
        floatData[i] = new float[size_x*size_y];
    }

    sprintf(filename, ".//Fields//Diag2D//Field2D%03ld",timestep / TimeStepDelayDiag2D);

    MPI_File_open(_world.MPIconf.comm_line(), filename, MPI_MODE_CREATE|MPI_MODE_WRONLY, MPI_INFO_NULL, &fField2D);

    for( auto i = 0; i < size_x; i++ ){
      for( auto j = 0; j < size_y; j++ ){
          floatData[0][i*size_y + j] = float(fieldE(i,j).x() );
          floatData[1][i*size_y + j] = float(fieldE(i,j).y() );
          floatData[2][i*size_y + j] = float(fieldE(i,j).z() );
          floatData[3][i*size_y + j] = float(fieldB(i,j).x() );
          floatData[4][i*size_y + j] = float(fieldB(i,j).y() );
          floatData[5][i*size_y + j] = float(fieldB(i,j).z() );
          floatData[6][i*size_y + j] = float(fieldJ(i,j).x() );
          floatData[7][i*size_y + j] = float(fieldJ(i,j).y() );
          floatData[8][i*size_y + j] = float(fieldJ(i,j).z() );
      }
    }
    
    auto sumSize_x = _world.MPIconf.accum_sum_line(size_x);
    
    long startWrite = sumSize_x * size_y * sizeof(float) + 2 * sizeof(float);

    if(_world.MPIconf.is_last_line()){
        info = float(sumSize_x + size_x);
        MPI_File_write_at(fField2D, 0, &info, 1, MPI_FLOAT, &status);
        info = float(size_y);
        MPI_File_write_at(fField2D, sizeof(float), &info, 1, MPI_FLOAT, &status);
        sizeWriteField = (sumSize_x + size_x) * size_y * sizeof(float);
    }
    

    MPI_Bcast(&sizeWriteField, 1, MPI_LONG, _world.MPIconf.last_line(), _world.MPIconf.comm_line() );

    //int startWrite = _world.MPIconf.rank_line()*(PlasmaCellsX_glob/_world.MPIconf.size_line())*size_y*sizeof(float) + 2*sizeof(float);
    
    //if(!_world.MPIconf.is_first_line() ){ 
    //  startWrite += DampCellsX_glob[0] * size_y * sizeof(float);
    //}
//    int sizeWrite = (PlasmaCellsX_glob + DampCellsX_glob[0] + DampCellsX_glob[1])*size_y*sizeof(float);
    //int sizeWrite = (PlasmaCellsX_glob + DampCellsX_glob[0] + DampCellsX_glob[1])*size_y*sizeof(float);
    
    for(auto i = 0; i<9; ++i){
        MPI_File_write_at(fField2D, startWrite + sizeWriteField*i,floatData[i], sizeData, MPI_FLOAT, &status);
    }
    
    MPI_File_close(&fField2D);
    
    for(auto i = 0; i<9; i++){
        delete[] floatData[i];
    }

}
/*
void RWriter::Diag_Fields2D(const Array2D<double3>& fieldE, const Array2D<double3>& fieldB,  const long& timestep, const MPI_Topology& MPIconf){
    MPI_File fField2D;
    MPI_Status status;
    
    if (MPIconf.RankDepth != 0) return;

    char filename[100];
    float info;
    long nd1 = fieldE.size_d1();
    long nd2 = fieldE.size_d2();
    int sizeData = (nd1 - ADD_NODES) * nd2;
    static float* floatData[6];

    for(auto i = 0; i<6; i++)
        floatData[i] = new float[nd1*nd2];

    sprintf(filename, ".//Fields//Diag2D//Field2D%03ld",timestep / TimeDelay);

    MPI_File_open(MPIconf.CommLine, filename, MPI_MODE_CREATE|MPI_MODE_WRONLY, MPI_INFO_NULL, &fField2D);

    for( auto i = 0; i < nd1; ++i ){
        for( auto j = 0; j < nd2; ++j ){
            floatData[0][i*nd2 + j] = float( fieldE(i,j).x() );
            floatData[1][i*nd2 + j] = float( fieldE(i,j).y() );
            floatData[2][i*nd2 + j] = float( fieldE(i,j).z() );
            floatData[3][i*nd2 + j] = float( fieldB(i,j).x() );
            floatData[4][i*nd2 + j] = float( fieldB(i,j).y() );
            floatData[5][i*nd2 + j] = float( fieldB(i,j).z() );
        }
    }
    
    if(MPIconf.RankLine == 0){
          info = float(PlasmaCellsX_glob + DampCellsX_glob[0] + DampCellsX_glob[1]);
          MPI_File_write_at(fField2D, 0, &info, 1, MPI_FLOAT, &status);
          info = float(nd2);
          MPI_File_write_at(fField2D, sizeof(float), &info, 1, MPI_FLOAT, &status);
    }
    
    int startWrite = MPIconf.RankLine * (PlasmaCellsX_glob / MPIconf.SizeLine) * nd2 * sizeof(float) + 2*sizeof(float);
    
    if(MPIconf.RankLine != 0) startWrite += DampCellsX_glob[0] * nd2 * sizeof(float);
        int sizeWrite = (PlasmaCellsX_glob + DampCellsX_glob[0] + DampCellsX_glob[1]) * nd2 * sizeof(float);
    
    for(auto i = 0; i<6; ++i)
        MPI_File_write_at(fField2D, startWrite + sizeWrite*i,floatData[i], sizeData, MPI_FLOAT, &status);
    
    MPI_File_close(&fField2D);

}
*/
