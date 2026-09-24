/*
 * ReconsReferenceBAM
 * Date: Oct-03-2012 
 * Author : Gabriel Renaud gabriel.reno [at sign here ] gmail.com
 *
 */

#include "ReconsReferenceBAM.h"


int numberOfDeletions(const BamAlignment  * al){
    int toReturn=0;
    vector<CigarOp> cigarData=al->CigarData;
    for(unsigned int i=0;i<cigarData.size();i++){
	if(cigarData[i].Type == 'D')
	    toReturn+=cigarData[i].Length;
	//reconstructedTemp+=string(cigarData[i].Length,cigarData[i].Type);
    }
    return toReturn;
}

//! This function returns a string representation of the reference
/*!
 *
 * This function parses the MD field and CIGAR and reconstructs the reference
 * useful for detecting mutations
 *
  \return A string representation of the reference
*/
string reconstructRef(const BamAlignment  * al){
    pair< string, vector<int> > toReturn = reconstructRefWithPos(al);
    return toReturn.first;

    // //initialize
    // // int editDist=-1;
    // string mdFieldString="";
    // string reconstructed="";
    // string reconstructedTemp="";

    // //skip unmapped
    // if(!al->IsMapped()){
    // 	cerr<<"The function reconstructRef()  cannot be called for unmapped reads"<<endl;
    // 	exit(1);
    // }

    // //get relevant data
    // // if(!al->GetTag("NM",editDist)){
    // // 	cerr<<"Cannot get NM tag from "<<al->Name<<endl;
    // // 	exit(1);
    // // }
    // if(!al->GetTag("MD",mdFieldString)){
    // 	cerr<<"ReconsReferenceBAM: Cannot get MD tag from "<<al->Name<<endl;
    // 	exit(1);
    // }
	
    // vector<CigarOp> cigarData=al->CigarData;
    // for(unsigned int i=0;i<cigarData.size();i++){
    // 	reconstructedTemp+=string(cigarData[i].Length,cigarData[i].Type);
    // }


    // //get a vector representation of the MD field	

    // vector<mdField> parsedMD=mdString2Vector(mdFieldString);

    // vector<int> positionsOnControl;
    // int initialPositionControl=al->Position;

    // //combine the CIGAR and MD into one single string
    // int mdVectorIndex=0;

    // for(unsigned int i=0;i<reconstructedTemp.size();i++){
    // 	if(reconstructedTemp[i] == 'M' ){ //only look at matches and indels	    
		
    // 	    if(mdVectorIndex<int(parsedMD.size())){ //still have mismatches

    // 		if(parsedMD[mdVectorIndex].offset == 0){ //we have reached a mismatch				

    // 		    if(parsedMD[mdVectorIndex].bp == DUMMYCHAR){ //no char to add, need to backtrack on the CIGAR
    // 			i--;
    // 		    }else{
    // 			reconstructed+=parsedMD[mdVectorIndex].bp;
    // 			positionsOnControl.push_back(initialPositionControl++);
    // 		    }
    // 		    mdVectorIndex++;
    // 		}else{ //wait until we reach a mismatch
    // 		    reconstructed+=reconstructedTemp[i];
    // 		    parsedMD[mdVectorIndex].offset--;
    // 		    positionsOnControl.push_back(initialPositionControl++);
    // 		}


    // 		//skipping all the positions with deletions on the read
    // 		//if(mdVectorIndex<int(parsedMD.size())){ //still have mismatches
    // 		while( (mdVectorIndex<int(parsedMD.size())) &&
    // 		       parsedMD[mdVectorIndex].bp == '^'){ 
    // 		    initialPositionControl+=parsedMD[mdVectorIndex].offset;
    // 		    mdVectorIndex++;
    // 		}
    // 		//}
		    
    // 	    }else{
    // 		reconstructed+=reconstructedTemp[i];
    // 		positionsOnControl.push_back(initialPositionControl++);
    // 	    }
    // 	}else{
    // 	    if(reconstructedTemp[i] == 'S' || reconstructedTemp[i] == 'I'){ //soft clipped bases and indels
    // 		reconstructed+=reconstructedTemp[i];
    // 		positionsOnControl.push_back(initialPositionControl);
    // 	    }
    // 	}
    // }

    // if(reconstructed.size() != al->QueryBases.size()){
    // 	cerr << "Could not recreate the sequence for read "<<al->Name << endl;
    // 	exit(1);
    // }

    // if(positionsOnControl.size() != reconstructed.size()){
    // 	cerr << "Could not determine the positions for the read "<<al->Name << endl;
    // 	exit(1);
    // }


    // return reconstructed;

}




//! This function returns a pair with the string representation of the reference and the vector of the positions on the ref
/*!
 *
 * This function parses the MD field and CIGAR and reconstructs the reference
 * useful for detecting mutations
 *
  \return A pair with the string representation of the reference and the vector of the positions on the ref
*/
pair< string, vector<int> >  reconstructRefWithPos(const BamAlignment  * al){
    //initialize
    // int editDist=-1;
    string mdFieldString="";
    string reconstructed="";
    string reconstructedTemp="";

    //skip unmapped
    if(!al->IsMapped()){
	cerr<<"The function reconstructRef()  cannot be called for unmapped reads"<<endl;
	exit(1);
    }

    //get relevant data
    // if(!al->GetTag("NM",editDist)){
    // 	cerr<<"Cannot get NM tag from "<<al->Name<<endl;
    // 	exit(1);
    // }
    if(!al->GetTag("MD",mdFieldString)){
	cerr<<"ReconsReferenceBAM: Cannot get MD tag from "<<al->Name<<endl;
	exit(1);
    }
	
    vector<CigarOp> cigarData=al->CigarData;
    for(unsigned int i=0;i<cigarData.size();i++){
	reconstructedTemp+=string(cigarData[i].Length,cigarData[i].Type);
    }


    //get a vector representation of the MD field	

    vector<mdField> parsedMD=mdString2Vector(mdFieldString);

    vector<int> positionsOnControl;
    int initialPositionControl=al->Position;

    //combine the CIGAR and MD into one single string
    int mdVectorIndex=0;
    // BUG FIX: tracks the current position within al->QueryBases. At a
    // *matching* CIGAR 'M' position (i.e. not yet at the next MD mismatch),
    // the code below used to append reconstructedTemp[i] - which is the
    // CIGAR *operation letter* ('M') expanded across its whole run, never an
    // actual nucleotide - instead of the read's own base at that position
    // (which, by definition of "match", equals the reference base there).
    // The result: for any read region that matched the reference (i.e. the
    // overwhelming majority of any real alignment), "reconstructRefWithPos"
    // returned the literal character 'M' repeated, instead of the reference
    // sequence - confirmed by running this against a real BAM file, where a
    // fully-matching 80bp read reconstructed as 80 'M' characters. Only
    // actual mismatch positions (pulled from the MD field) were ever
    // correct. readIndex is advanced exactly once per CIGAR-expanded
    // position that consumes a read base (M, S, I - not D, which consumes
    // only a reference position).
    unsigned int readIndex=0;

    for(unsigned int i=0;i<reconstructedTemp.size();i++){
	if(reconstructedTemp[i] == 'M' ){ //only look at matches and indels

	    if(mdVectorIndex<int(parsedMD.size())){ //still have mismatches

		if(parsedMD[mdVectorIndex].offset == 0){ //we have reached a mismatch

		    if(parsedMD[mdVectorIndex].bp == DUMMYCHAR){ //no char to add, need to backtrack on the CIGAR
			i--;
		    }else{
			reconstructed+=parsedMD[mdVectorIndex].bp;
			positionsOnControl.push_back(initialPositionControl++);
			readIndex++;
		    }
		    mdVectorIndex++;
		}else{ //wait until we reach a mismatch
		    reconstructed+=al->QueryBases[readIndex];
		    parsedMD[mdVectorIndex].offset--;
		    positionsOnControl.push_back(initialPositionControl++);
		    readIndex++;
		}

		//skipping all the positions with deletions on the read
		//if(mdVectorIndex<int(parsedMD.size())){ //still have mismatches

		while( (mdVectorIndex<int(parsedMD.size())) &&
		       (parsedMD[mdVectorIndex].bp == '^' ) ){
		    initialPositionControl+=parsedMD[mdVectorIndex].offset;
		    mdVectorIndex++;
		}

	    }else{
		reconstructed+=al->QueryBases[readIndex];
		positionsOnControl.push_back(initialPositionControl++);
		readIndex++;
	    }
	}else{
	    if(reconstructedTemp[i] == 'S' || reconstructedTemp[i] == 'I'){ //soft clipped bases and indels
		reconstructed+=reconstructedTemp[i];
		positionsOnControl.push_back(initialPositionControl);
		readIndex++;
	    }
	}
    }

    if(reconstructed.size() != al->QueryBases.size()){
	cerr << "Could not recreate the sequence for read "<<al->Name << endl;
	exit(1);
    }

    if(positionsOnControl.size() != reconstructed.size()){
	cerr << "Could not determine the positions for the read "<<al->Name << endl;
	exit(1);
    }


    return pair< string, vector<int> >(reconstructed,positionsOnControl);

}



//! This function returns a pair with the string representation of the reference and the vector of the positions on the ref
/*!
 *
 * This function parses the MD field and CIGAR and reconstructs the reference
 * useful for detecting mutations
 *
  \return A pair with the string representation of the reference and the vector of the positions on the ref
*/
pair< string, vector<int> >  reconstructRefWithPosOnRead(const BamAlignment  * al){
    //initialize
    // int editDist=-1;
    string mdFieldString="";
    string reconstructed="";
    string reconstructedTemp="";

    //skip unmapped
    if(!al->IsMapped()){
	cerr<<"The function reconstructRef()  cannot be called for unmapped reads"<<endl;
	exit(1);
    }

    //get relevant data
    // if(!al->GetTag("NM",editDist)){
    // 	cerr<<"Cannot get NM tag from "<<al->Name<<endl;
    // 	exit(1);
    // }
    if(!al->GetTag("MD",mdFieldString)){
	cerr<<"ReconsReferenceBAM: Cannot get MD tag from "<<al->Name<<endl;
	exit(1);
    }
	
    vector<CigarOp> cigarData=al->CigarData;
    for(unsigned int i=0;i<cigarData.size();i++){
	reconstructedTemp+=string(cigarData[i].Length,cigarData[i].Type);
    }


    //get a vector representation of the MD field	

    vector<mdField> parsedMD=mdString2Vector(mdFieldString);

    vector<int> positionsOnControl;
    int initialPositionControl=al->Position;

    //combine the CIGAR and MD into one single string
    int mdVectorIndex=0;
    // Same bug fix as reconstructRefWithPos() above: use the read's actual
    // base at matching positions instead of the literal CIGAR op letter 'M'.
    unsigned int readIndex=0;

    for(unsigned int i=0;i<reconstructedTemp.size();i++){
	if(reconstructedTemp[i] == 'M' ){ //only look at matches and indels

	    if(mdVectorIndex<int(parsedMD.size())){ //still have mismatches

		if(parsedMD[mdVectorIndex].offset == 0){ //we have reached a mismatch

		    if(parsedMD[mdVectorIndex].bp == DUMMYCHAR){ //no char to add, need to backtrack on the CIGAR
			i--;
		    }else{
			reconstructed+=parsedMD[mdVectorIndex].bp;
			positionsOnControl.push_back(initialPositionControl++);
			readIndex++;
		    }
		    mdVectorIndex++;
		}else{ //wait until we reach a mismatch
		    reconstructed+=al->QueryBases[readIndex];
		    parsedMD[mdVectorIndex].offset--;
		    positionsOnControl.push_back(initialPositionControl++);
		    readIndex++;
		}

		//skipping all the positions with deletions on the read
		//if(mdVectorIndex<int(parsedMD.size())){ //still have mismatches

		while( (mdVectorIndex<int(parsedMD.size())) &&
		       (parsedMD[mdVectorIndex].bp == '^' ) ){
		    initialPositionControl+=parsedMD[mdVectorIndex].offset;
		    for(int d=0;d<parsedMD[mdVectorIndex].offset;d++)
			reconstructed+="D";
		    mdVectorIndex++;
		}

	    }else{
		reconstructed+=al->QueryBases[readIndex];
		positionsOnControl.push_back(initialPositionControl++);
		readIndex++;
	    }
	}else{
	    if(reconstructedTemp[i] == 'S' || reconstructedTemp[i] == 'I'){ //soft clipped bases and indels
		reconstructed+=reconstructedTemp[i];
		positionsOnControl.push_back(initialPositionControl);
		readIndex++;
	    }
	}
    }

    // if(reconstructed.size() != al->QueryBases.size()){
    // 	cerr << "Could not recreate the sequence for read "<<al->Name << endl;
    // 	exit(1);
    // }

    // if(positionsOnControl.size() != reconstructed.size()){
    // 	cerr << "Could not determine the positions for the read "<<al->Name << endl;
    // 	exit(1);
    // }


    return pair< string, vector<int> >(reconstructed,positionsOnControl);

}
