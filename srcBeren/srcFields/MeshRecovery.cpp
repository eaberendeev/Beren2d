#include "Mesh.h"

void read_array_from_recovery(const std::string& dataName, Array2D<double3>& field, const MPI_Topology &MPIconf){

  FILE *fFields;
  char filename[50];
  long info1,info2;
  auto size1 = field.size_d1();
  auto size2 = field.size_d2();
      
  if( MPIconf.is_master_depth() ){

    sprintf(filename, (dataName + "%03ld").c_str(),MPIconf.rank_line() );  
     
    fFields = fopen(filename, "rb");
        
    size_t result = fread(&info1, sizeof(long), 1, fFields);
    assert(result == sizeof(long) && "Number of reading byte is incorrect");

    result = fread(&info2, sizeof(long), 1, fFields);
    assert(result == sizeof(long) && "Number of reading byte is incorrect");

    assert(info1 ==  size1 && info2 ==  size2 && "Invalid Field size from read");
      
    result = fread(&field.data(0), 3*size1*size2*sizeof(double), 1, fFields);    
    assert(result == 3*size1*size2*sizeof(double) && "Number of reading byte is incorrect");

    fclose(fFields);

  }

  MPI_Bcast( &field.data(0), 3*size1*size2, MPI_DOUBLE, 0, MPIconf.comm_depth() );
  
}


void Mesh::read_from_recovery(const MPI_Topology &MPIconf){
	read_array_from_recovery(".//Recovery//Fields//FieldsE",fieldE,MPIconf);	
	read_array_from_recovery(".//Recovery//Fields//FieldsB",fieldB,MPIconf);	
	
	if(DAMP_FIELDS == PML){
		read_array_from_recovery(".//Recovery//Fields//FieldsEPML",fieldEp,MPIconf);	
		read_array_from_recovery(".//Recovery//Fields//FieldsBPML",fieldBp,MPIconf);
  }	
} 

void write_array_to_recovery(const std::string& dataName, const Array2D<double3>& field,const MPI_Topology &MPIconf){
    FILE *fFields;
    char filename[50];
    long info;
    auto size1 = field.size_d1();
    auto size2 = field.size_d2();

    sprintf(filename, (dataName + "%03ld").c_str(),MPIconf.rank_line() );

    fFields = fopen(filename, "wb");

    info = size1;
    fwrite(&info, sizeof(long), 1, fFields);
    info = size2;
    fwrite(&info, sizeof(long), 1, fFields);
    
    fwrite(&field.data(0), 3*size1*size2*sizeof(double), 1, fFields);
    
    fclose(fFields);
  
}

void Mesh::write_recovery(const MPI_Topology &MPIconf) const {
  
  write_array_to_recovery(".//Recovery//Fields//FieldsE", fieldE,MPIconf);
  write_array_to_recovery(".//Recovery//Fields//FieldsB", fieldB,MPIconf);
  
  if(DAMP_FIELDS == PML){
    write_array_to_recovery(".//Recovery//Fields//FieldsEPML", fieldEp,MPIconf);
    write_array_to_recovery(".//Recovery//Fields//FieldsBPML", fieldBp,MPIconf);
  }
}
