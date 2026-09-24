#ifndef libgab_h
#define libgab_h


#include <stdint.h>
#include <bitset>
#include <cmath> 
#include <limits> 
#include <string> 
#include <vector> 
#include <stdio.h>
#include <stdlib.h>
#include <sstream> 
#include <iostream>
#include <fstream>
#include <ctime>
#include <map> 
#include <iomanip>
#include <memory>
#include <algorithm>
#include <functional>
#include <sys/time.h> //for srand
#include <iterator>
#include <type_traits>


//For directory/file operations
#include <sys/types.h>
#include <sys/stat.h>
#include <unistd.h> 
#include <dirent.h>
#include <gzstream.h>
#include <errno.h>
#include <sys/resource.h>
#include <pwd.h>


using namespace std;

// These used to be plain header-scope "static bool" flags. Because libgab.h
// is included into multiple translation units, "static" at namespace scope
// gives each TU its own independent copy of the flag, so the "have we
// already seeded" bookkeeping was not actually shared across the program:
// every TU would reseed the process-wide rand()/drand48() generators (using
// millisecond-resolution wall-clock time) the first time any of its own
// random functions were called. Seeding now goes through the two helpers
// below instead; a function-local static inside an inline function is
// guaranteed by the standard to be a single, thread-safely-initialized
// instance shared by every translation unit.
inline void ensureSrandSeeded(){
    static bool srandCalled=false;
    if(!srandCalled){
	timeval time;
	gettimeofday(&time, NULL);
	srand(  long((time.tv_sec * 1000) + (time.tv_usec / 1000)) );
	srandCalled=true;
    }
}

inline void ensureSrand48Seeded(){
    static bool srand48Called=false;
    if(!srand48Called){
	timeval time;
	gettimeofday(&time, NULL);
	srand48(  long((time.tv_sec * 1000) + (time.tv_usec / 1000)) );
	srand48Called=true;
    }
}



inline char upper(const char c){
    return char(toupper(c));
}


//Check if it is either A,C,G,T,N
inline bool isValidDNA(const char c){
    char _c= upper(c);

    if(_c ==    'A')
	return true;
    if(_c ==    'C')
	return true;
    if(_c ==    'G')
	return true;
    if(_c ==    'T')
	return true;
    if(_c ==    'N')
	return true;
    return false;
}



//Check if it is either on of the ambiguous UIPAC code
inline bool isAmbiguousUIPAC(const char c){
    char _c= upper(c);

    if(_c ==    'R')
	return true;
    if(_c ==    'Y')
	return true;
    if(_c ==    'S')
	return true;
    if(_c ==    'W')
	return true;
    if(_c ==    'K')
	return true;
    if(_c ==    'M')
	return true;
    if(_c ==    'B')
	return true;
    if(_c ==    'D')
	return true;
    if(_c ==    'H')
	return true;
    if(_c ==    'V')
	return true;

    return false;
}




//Check if it is either A,C,G,T
inline bool isResolvedDNA(const char c){
    char _c= upper(c);

    if(_c ==    'A')
	return true;
    if(_c ==    'C')
	return true;
    if(_c ==    'G')
	return true;
    if(_c ==    'T')
	return true;
    return false;
}

inline int base2int(const char c){
    char _c= upper(c);

    if(_c ==    'N')
	return 0;
    if(_c ==    'A')
	return 1;
    if(_c ==    'C')
	return 2;
    if(_c ==    'G')
	return 3;
    if(_c ==    'T')
	return 4;
    cerr<<"libgab.h base2int() Invalid base "<<c<<endl;
    exit(1);
}

inline int baseResolved2int(const char c){
    char _c= upper(c);
    if(_c == 'A')
	return 0;
    if(_c == 'C')
	return 1;
    if(_c == 'G')
	return 2;
    if(_c == 'T')
	return 3;
    cerr<<"libgab.h baseResolved2int() Invalid base "<<c<<endl;
    exit(1);
}

//Returns an index for every 2mer of different base A,C,G,T
inline int dimer2index(const char c1,const char c2){
    char _c1= upper(c1);
    char _c2= upper(c2);


    if(_c1     ==    'A'){

	if(_c2 ==    'C')
	    return 0;
	if(_c2 ==    'G')
	    return 1;
	if(_c2 ==    'T')
	    return 2;

	cerr<<"Libgab.h:1 dimer2index invalid dimer "<<c1<<" "<<c2<<endl;
	exit(1);
    }


    if(_c1     ==    'C'){

	if(_c2 ==    'A')
	    return 3;
	if(_c2 ==    'G')
	    return 4;
	if(_c2 ==    'T')
	    return 5;

	cerr<<"Libgab.h:2 dimer2index invalid dimer "<<c1<<" "<<c2<<endl;
	exit(1);
    }


    if(_c1     ==    'G'){

	if(_c2 ==    'A')
	    return 6;
	if(_c2 ==    'C')
	    return 7;
	if(_c2 ==    'T')
	    return 8;

	cerr<<"Libgab.h:3 dimer2index invalid dimer "<<c1<<" "<<c2<<endl;
	exit(1);
    }



    if(_c1     ==    'T'){

	if(_c2 ==    'A')
	    return 9;
	if(_c2 ==    'C')
	    return 10;
	if(_c2 ==    'G')
	    return 11;

	cerr<<"Libgab.h:4 dimer2index invalid dimer "<<c1<<" "<<c2<<endl;
	exit(1);
    }



    cerr<<"Libgab.h:5 dimer2index invalid dimer "<<c1<<" "<<c2<<endl;
    exit(1);
}



//Returns an index for every 2mer of different base A=0,C=1,G=2,T=3
inline int dimer2indexInt(const int c1,const int c2){
		
    if(c1     ==    0){

	if(c2 ==    1)
	    return 0;
	if(c2 ==    2)
	    return 1;
	if(c2 ==    3)
	    return 2;

	cerr<<"Libgab.h:1 dimer2indexInt invalid dimer "<<c1<<" "<<c2<<endl;
	exit(1);
    }


    if(c1     ==    1){

	if(c2 ==    0)
	    return 3;
	if(c2 ==    2)
	    return 4;
	if(c2 ==    3)
	    return 5;

	cerr<<"Libgab.h:2 dimer2indexInt invalid dimer "<<c1<<" "<<c2<<endl;
	exit(1);
    }


    if(c1     ==    2){

	if(c2 ==    0)
	    return 6;
	if(c2 ==    1)
	    return 7;
	if(c2 ==    3)
	    return 8;

	cerr<<"Libgab.h:3 dimer2indexInt invalid dimer "<<c1<<" "<<c2<<endl;
	exit(1);
    }



    if(c1     ==    3){//3

	if(c2 ==    0)
	    return 9;
	if(c2 ==    1)
	    return 10;
	if(c2 ==    2)
	    return 11;

	cerr<<"Libgab.h:4 dimer2indexInt invalid dimer "<<c1<<" "<<c2<<endl;
	exit(1);
    }



    cerr<<"Libgab.h:5 dimer2indexInt invalid dimer "<<c1<<" "<<c2<<endl;
    exit(1);
}




//Returns an index for every 2mer of different
inline int twoBases2index(const char c1,const char c2){
    char _c1= upper(c1);
    char _c2= upper(c2);

    if(_c1     ==    'A'){

	if(_c2 ==    'A')
	    return 0;
	if(_c2 ==    'C')
	    return 1;
	if(_c2 ==    'G')
	    return 2;
	if(_c2 ==    'T')
	    return 3;

	cerr<<"Libgab.h:1 twoBases2index invalid dimer "<<c1<<" "<<c2<<endl;
	exit(1);
    }


    if(_c1     ==    'C'){


	if(_c2 ==    'A')
	    return 4;
	if(_c2 ==    'C')
	    return 5;
	if(_c2 ==    'G')
	    return 6;
	if(_c2 ==    'T')
	    return 7;

	cerr<<"Libgab.h:2 twoBases2index invalid dimer "<<c1<<" "<<c2<<endl;
	exit(1);
    }


    if(_c1     ==    'G'){

	if(_c2 ==    'A')
	    return 8;
	if(_c2 ==    'C')
	    return 9;
	if(_c2 ==    'G')
	    return 10;
	if(_c2 ==    'T')
	    return 11;


	cerr<<"Libgab.h:3 twoBases2index invalid dimer "<<c1<<" "<<c2<<endl;
	exit(1);
    }



    if(_c1     ==    'T'){

	if(_c2 ==    'A')
	    return 12;
	if(_c2 ==    'C')
	    return 13;
	if(_c2 ==    'G')
	    return 14;
	if(_c2 ==    'T')
	    return 15;

	cerr<<"Libgab.h:4 twoBases2index invalid dimer "<<c1<<" "<<c2<<endl;
	exit(1);
    }



    cerr<<"Libgab.h:5 twoBases2index invalid dimer "<<c1<<" "<<c2<<endl;
    exit(1);
}




inline char complement(const char c){
    if(c ==    'A')
	return 'T';

    if(c ==    'C')
	return 'G';

    if(c ==    'G')
	return 'C';

    if(c ==    'T')
	return 'A';



    if(c ==    'a')
	return 't';

    if(c ==    'c')
	return 'g';

    if(c ==    'g')
	return 'c';

    if(c ==    't')
	return 'a';



    if(c ==    'N')
	return 'N';

    cerr<<"Libgab.h: complement: Invalid base pair="<<c<<endl;
    exit(1);
}

//A=0,C=1,G=2,T=3
inline int complementInt(const int c){
    if( c>=0 && c<=3 )
	return (3-c);

    /* if(c ==     0) */
    /* 	return  3; */

    /* if(c ==     1) */
    /* 	return  2; */

    /* if(c ==     2) */
    /* 	return  1; */

    /* if(c ==     3) */
    /* 	return  0; */


    cerr<<"Libgab.h: complementInt: Invalid base pair="<<c<<endl;
    exit(1);
}



inline string reverseComplement(const string & inputString){
    string toReturn="";
    if(inputString.size() >0 )	
	for(int i=(inputString.size()-1);i>=0;i--){
	    toReturn+=complement( inputString[i] );
	}

    return toReturn;
}

inline bool starsWith(const string & header,const string & tocheck){
    return (header.substr(0, min(header.length(),tocheck.length()) ) == tocheck);
}



	
inline string boolStringify(const bool b){
    return b ? "true" : "false";
}


inline string booleanAsString(bool toprint){
    if(toprint)
	return string("currently turned on/used");
    else
	return string("not on/not used");
}


inline bool validOneBP(string & toCheck){
    if(toCheck.length() != 1)
	return false;
    char mychar=toupper(toCheck[0]);

    if(mychar == 'A')
	return true;
    if(mychar == 'C')
	return true;
    if(mychar == 'G')
	return true;
    if(mychar == 'T')
	return true;

    return false;
}

inline bool validAltBP(const string & toCheck){
    if(toCheck.length() != 1)
	return false;
    char mychar=toupper(toCheck[0]);

    if(mychar == '.')
	return true;
    if(mychar == 'A')
	return true;
    if(mychar == 'C')
	return true;
    if(mychar == 'G')
	return true;
    if(mychar == 'T')
	return true;

    return false;
}



/* inline string returnFirstToken(string & toparse,string & delim){ */
/*     size_t found; */
/*     string toreturn; */
/*     found=toparse.find(delim); */
/*     if (found!=string::npos){ */
/* 	toreturn=toparse.substr(0,found); */
/* 	toparse.erase(0,found+delim.length()); */
/* 	return toreturn; */
/*     } */
/*     toreturn=toparse; */
/*     toparse.erase(0,toparse.length()); */
/*     return toreturn; */
/* } */


/* inline vector<string> allTokens(string  & toparse,string & delim){ */
/*     vector<string> toReturn; */
   
/*     string token=returnFirstToken(toparse,delim); */
/*     while(token.length()!=0){ */
/* 	toReturn.push_back(token); */
/* 	token=returnFirstToken(toparse,delim); */
/*     } */
		
/*     return toReturn; */
/* } */



inline vector<string> allTokens(const string  & toparse,const char  delim){
    vector<string> toReturn;
    size_t lastfound=-1;
    while(true){
	size_t found = toparse.find(delim,lastfound+1);
	if (found!=string::npos){
	    toReturn.push_back(toparse.substr(lastfound+1,found-lastfound-1));
	    lastfound=found;
	}else{
	    toReturn.push_back(toparse.substr(lastfound+1));
	    break;
	}
    }
	       
    return toReturn;
}


inline vector<string> allTokensWhiteSpaces(const string  & toparse){

    istringstream iss(toparse);
    //solution taken from https://stackoverflow.com/questions/236129/the-most-elegant-way-to-iterate-the-words-of-a-string
    vector<string> toReturn; 
 
    copy(istream_iterator<string>(iss),
	 istream_iterator<string>(),
	 back_inserter(toReturn));

	       
    return toReturn;
}


/* inline vector<string> allTokens(const string  & toparse,const string & delim){ */
/*     if(delim.size() == 0){ */
/* 	cerr<<"Libgab.h: allTokens: delim must have at least one char"<<endl; */
/* 	exit(1); */
/*     } */
/*     /\* if(delim.size() == 1) *\/ */
/*     /\* 	return allTokens(toparse,delim[0]); *\/ */

/*     cerr<<"Libgab.h: allTokens: to implement"<<endl; */
/*     exit(1); */

/*     /\* vector<string> toReturn; *\/ */

 
		
/*     /\* return toReturn; *\/ */
/* } */


inline bool isInsert(const string & toCheck){
    vector<string> allt =allTokens(toCheck,',');
    for(unsigned int i=0;i<allt.size();i++){
	if(allt[i].length() > 1)
	    return true;
    }
    return false;
}




// Ownership: returns a heap-allocated map that the caller owns and must
// `delete` (a raw owning pointer is a leak-prone pattern in general, but the
// return type is kept as-is here rather than switched to e.g. unique_ptr, to
// avoid breaking every existing caller that already does `delete result`).
inline map<string, string> * info2map(const string & info){
    map<string, string> * toReturn = new map<string, string>() ;
    vector<string> fields=allTokens(info,';');
    for(unsigned int i=0;i<fields.size();i++){
	size_t found = fields[i].find("=");
	if (found!=string::npos){
	    (*toReturn)[fields[i].substr(0,found)]=fields[i].substr(found+1);
	}else{
	    (*toReturn)[fields[i]]="";
	}
    }
    return toReturn;
}




inline unsigned int string2uint(const string & s){
    // BEHAVIOR FIX: base 0 tells strtoul() to auto-detect the number base
    // from the string's own prefix, so a zero-padded decimal id like "010"
    // was silently parsed as *octal* 8 instead of decimal 10 (and "0x1F" as
    // hex 31) - surprising for a function whose name promises plain decimal
    // parsing. Base 10 is now used explicitly.
    return (unsigned int)strtoul(s.c_str(),NULL,10);
}



template <typename T>
string stringify(const T i){
    stringstream s;
    s << i;
    return s.str();
}
	
template <typename T>
T destringify( const string& s ){
    istringstream i(s);
    T x;
    if (!(i >> x)){
	cerr<<"Libgab.cpp: destringify() Unable to convert string=\""<<s<<"\""<<endl;
	exit(1);
    }
    return x;
} 
	



inline string printDoubleAsWhitePaddedString(double d,int digits,int precision){
    // Previously: a VLA (non-standard C++) sized only for the *requested*
    // width, filled with sprintf() - if the actual formatted value needed
    // more characters than "digits" (e.g. a bigger integer part, or a
    // negative sign that wasn't budgeted for), sprintf() wrote past the end
    // of the stack buffer (stack corruption). ostringstream/setw never
    // overflows: it simply doesn't pad when the value is wider than requested,
    // exactly like printf's own "%*.*f" behavior in that case.
    ostringstream s;
    s << fixed << setprecision(precision) << setw(digits+precision+1) << d;
    return s.str();
}

inline string printIntAsWhitePaddedString(int i,int digits){
    ostringstream s;
    s << setw(digits) << i;
    return s.str();
}



inline bool isInt( const string& s ){
    istringstream i(s);
    uint64_t    x;
    double      y;

    if( !(i >> x) ){
	return false;
    }
    
    //check if double
    if( i >> y ){
	if(x!=uint64_t(y))
	    return false;	
    }

    return true;
} 

inline bool isPositiveInt( const string& s ){
    istringstream i(s);
    int    x;
    double y;

    if( !(i >> x) ){
	return false;
    }
    
    //check if double
    if( i >> y ){
	if(x!=int(y))
	    return false;	
    }

    if(x<0)
	return false;

    return true;
} 
	

template <typename T>
string var2binary(const T i){
    // Guard added: for a non-integral T (e.g. float/double) this used to
    // compile silently but produce a meaningless result - bitset's
    // constructor converts the *value* to an integer (truncating it) rather
    // than reinterpreting the type's actual bit representation, which is
    // almost certainly not what a caller asking for "the binary of my float"
    // would expect. Turned into a compile-time error instead.
    static_assert(std::is_integral<T>::value, "var2binary() only makes sense for integral types - for a float/double it would silently truncate the value instead of showing its bit representation");
    stringstream s;
    std::bitset<8*sizeof(i)> x(i);
    s << x;
    return s.str();
}
	

inline bool isDirectory(const string & dir){
    struct stat st;
    if(stat(dir.c_str(),&st) == 0)
	if( st.st_mode & S_IFDIR )
	    return true;
    
    return false;
}


inline bool isFile(const string & dir){
    struct stat st;
    if(stat(dir.c_str(),&st) == 0)
	if( st.st_mode & S_IFREG )
	    return true;
    
    return false;
}


inline vector<string>  getdir (const string & dir){
    vector<string> toReturn;
    DIR *dp;
    struct dirent *dirp;
    if(  !( dp  = opendir(dir.c_str())  ) ){
	cerr <<"Cannot open directory = "<<dir<<endl;
	exit(1);   
    }

    while(  (dirp = readdir(dp)) ){
        toReturn.push_back(string(dirp->d_name));
    }
    closedir(dp);


    return toReturn;
}


inline int editDistTwoStrings (string const & str1, string const & str2){
    if (str1.length() != str2.length()){
	cerr <<"editDistTwoStrings(): Cannot count edit distance for two sequences that have different lengths"<<endl;
	exit(1);   	
    }

    int editDist=0;

    for(unsigned int i=0;i<str1.length();i++){
	if ( str1[i] != str2[i] ){
	    editDist++;
	}
    }
    
    return editDist;
}

inline bool strEndsWith (string const &stringToLookIn, string const &suffix){
    if (stringToLookIn.length() >= suffix.length()) 
        return (stringToLookIn.compare (stringToLookIn.length() - suffix.length(), suffix.length(), suffix) == 0 );
    return false;
}


inline bool strBeginsWith (string const &stringToLookIn, string const &prefix){
    if (stringToLookIn.length() >= prefix.length()) 
        return (stringToLookIn.compare (0, prefix.length(), prefix) == 0 );
    return false;
}

template <typename T>
inline string arrayToString(const T toPrint[] ,const int size,const string separator=","){
    if(size == 0){
    	return "";
    }
    string toReturn="";
    for(int i=0;i<(size-1);i++){
    	toReturn+=(stringify(toPrint[i])+separator);
    }
    toReturn+=(stringify(toPrint[ size -1 ]));
    return toReturn;
}

template <typename T>
inline string vectorToString(const vector<T> & toPrint,const string separator=","){
    if(toPrint.size() == 0){
	return "";
    }
    string toReturn="";
    for(int i=0;i<(int(toPrint.size())-1);i++){
	toReturn+=(stringify(toPrint[i])+separator);
    }
    toReturn+=(stringify(toPrint[ toPrint.size() -1 ]));
    return toReturn;
}


template <typename T>
inline string iteratorToString(const T & toPrint,const char * separator=","){
    typename T::const_iterator it;
    stringstream s;
    if(!toPrint.empty()){
	typename T::const_iterator itEnd= toPrint.end();
	--itEnd;
	for(it=toPrint.begin();it!=itEnd;it++){
	    s<<*it<<separator;
	}
	s<<*itEnd;
    }else{
	s<<"";
    }    
    return s.str();
}


/* template <typename T> */
/* inline string iteratorToString(const T & toPrint,const char * separator=","){ */
/*     stringstream s; */
/*     ostream_iterator<typename T::value_type> out_it (s,separator); */

/*     if(toPrint.size() > 1){ */
/* 	copy ( toPrint.begin(), toPrint.end()-1, out_it ); */
/* 	s<<toPrint.back(); */
/*     }else{ */
/* 	if(toPrint.size() == 1){ */
/* 	    s<<toPrint.back(); */
/* 	}else{ */
/* 	    s<<""; */
/* 	} */
/*     } */
/*     return  s.str(); */
/* } */


inline string zeroPad(const int numberToOutput,const int amountOfZeros){
    stringstream s;
    s  << setfill('0') << setw(amountOfZeros) <<numberToOutput;
    return s.str();
}

inline bool randomBool(bool callSRAND=true){

    if(callSRAND)
	ensureSrandSeeded();

    if(rand() % 2 == 0)
    	return true;
    else
    	return false;
}


//returns an int betwen minV and maxV inclusive
inline int randomInt(int minV,int maxV,bool callSRAND=true){

    if(callSRAND)
	ensureSrand48Seeded();

    if( (maxV) < (minV) ){
	cerr<<"Libgab.h randomInt cannot generate an int between "<<minV<<" and "<<maxV<<endl;
	exit(1);
    }

    int temp = drand48()*(maxV-minV+1);
    return temp + minV;

    /* int temp  = rand() % (maxV-minV+1); */
    /* return temp + minV; */
}


//returns an int betwen minV and maxV inclusive
inline long double randomLongDouble(long double minV,long double maxV,bool callSRAND=true){
    if(callSRAND)
	ensureSrandSeeded();

    if( (maxV) < (minV) ){
	cerr<<"Libgab.h randomInt cannot generate an int between "<<minV<<" and "<<maxV<<endl;
	exit(1);
    }

    long double temp  = ( (long double)( rand() ) ) / ( (long double)(RAND_MAX) ) ;
    temp = temp * (maxV-minV);
    return temp + minV;
}



inline double randomProb(bool callSRAND=true){ //returns between 0 and 1
    if(callSRAND)
	ensureSrandSeeded();

    return double(rand())/double(RAND_MAX);
}

inline int callRand(){
    ensureSrandSeeded();
    return rand();
}



inline unsigned int randomUint(bool callSRAND=true){
    if(callSRAND)
	ensureSrand48Seeded();
    unsigned int toReturn = (unsigned int)(mrand48());
    return toReturn;
}


inline char randomBPExcept(const char c,bool callSRAND=true){
    // NOTE: callSRAND used to be accepted but silently ignored here (this
    // function always auto-seeded), unlike every sibling random function in
    // this file. It is now honoured for consistency.
    if(callSRAND)
	ensureSrandSeeded();
    if(c ==    'A')
	return "CGT"[ rand()%3 ];
    if(c ==    'C')
	return "AGT"[ rand()%3 ];
    if(c ==    'G')
	return "ACT"[ rand()%3 ];
    if(c ==    'T')
	return "ACG"[ rand()%3 ];

    return "ACGT"[ rand()%4 ];
}

//A=0,C=1,G=2,T=3
inline int randomBPExceptInt(const int c,bool callSRAND=true){
    if(c ==    0)
	return randomInt(1,3,callSRAND);

    if(c ==    1){
	int tr=randomInt(1,3,callSRAND);
	if(tr == 1) tr=0;
	return tr;
    }

    if(c ==    2){
	int tr=randomInt(0,2,callSRAND);
	if(tr == 2) tr=3;
	return tr;
    }

    if(c ==    3)
	return randomInt(0,2,callSRAND);

    return randomInt(0,3,callSRAND);
}


//A=0,C=1,G=2,T=3
inline int randomBPExceptIntTS(const int c){
    if(c ==    0)
	return 2;
    if(c ==    1)
	return 3;
    if(c ==    2)
	return 0;
    if(c ==    3)
	return 1;

	
    cerr<<"Libgab.h randomBPExceptIntTS wrong input: "<<c<<endl;
    exit(1);	
}

//A=0,C=1,G=2,T=3
inline int randomBPExceptIntTV(const int c,bool callSRAND=true){
    if(c ==    0 || c==2){//A,G
	if(randomBool(callSRAND))
	    return 1;//C
	else
	    return 3;//T
	//	return 2;
    }

    if(c ==    1 || c==3){//C,T
	if(randomBool(callSRAND))
	    return 0;//A
	else
	    return 2;//G
	//	return 3;
    }

    /* if(c ==    2){//G */
    /* 	if(randomBool()) */
    /* 	    return 1;//A */
    /* 	else */
    /* 	    return 3;//G */
    /* 	//	return 0; */
    /* } */

    /* if(c ==    3){//T */
    /* 	if(randomBool()) */
    /* 	    return 0;//A */
    /* 	else */
    /* 	    return 2;//G */
    /* 	//return 1; */
    /* } */

	
    cerr<<"Libgab.h randomBPExceptIntTV wrong input: "<<c<<endl;
    exit(1);	
}


inline string randomDNASeq(const int desiredLength,bool callSRAND=true){
  string toreturn="";
  if(callSRAND)
    ensureSrandSeeded();

  for(int i=0;i<desiredLength;i++){
    toreturn+= "ACGT"[ rand()%4 ];
  }
  return toreturn;
}

//! To trim white spaces
/*!
 *
 * Trims white spaces at the beginning and end of a string

  \param str : Address of string to trim
*/
static inline void trimWhiteSpacesBothEnds(string * str) {
    // Previously used std::ptr_fun/std::not1, which (a) are deprecated and
    // were removed from the C++ standard as of C++17 (libstdc++ still ships
    // them, deprecated, but that is not guaranteed on every standard library),
    // and (b) passed plain `char` straight into isspace(), which is undefined
    // behavior for negative char values (any byte > 0x7F on a platform where
    // char is signed, e.g. non-ASCII/UTF-8 bytes) - isspace() only accepts a
    // value representable as unsigned char, or EOF. Casting to unsigned char
    // first fixes that.
    auto notSpace = [](unsigned char c){ return !isspace(c); };
    str->erase(str->begin(), find_if(str->begin(), str->end(), notSpace));
    str->erase(find_if(str->rbegin(), str->rend(), notSpace).base(), str->end());//


}


//! Returns an integer between 0 and 15  for base {A,C,G,T}x{A,C,G,T}
/*!
 * This function returns an integer according to the following table:
 * 
 * AA  0 
 * AC  1
 * AG  2
 * AT  3
 * CA  4
 * CC  5
 * CG  6
 * CT  7
 * GA  8
 * GC  9
 * GG 10
 * GT 11
 * TA 12
 * TC 13
 * TG 14
 * TT 15
*/
inline int allelePair2Int(char bp1,char bp2){
    char _bp1= upper(bp1);
    char _bp2= upper(bp2);

    if(_bp1 == 'A'){
	if(_bp2 == 'A'){
	    return 0;
	}
	if(_bp2 == 'C'){
	    return 1;
	}
	if(_bp2 == 'G'){
	    return 2;
	}
	if(_bp2 == 'T'){
	    return 3;
	}
    }

    if(_bp1 == 'C'){
	if(_bp2 == 'C'){
	    return 5;
	}
	if(_bp2 == 'T'){
	    return 7;
	}
	if(_bp2 == 'A'){
	    return 4;
	}
	if(_bp2 == 'G'){
	    return 6;
	}
    }


    if(_bp1 == 'G'){
	if(_bp2 == 'G'){
	    return 10;
	}
	if(_bp2 == 'A'){
	    return 8;
	}
	if(_bp2 == 'C'){
	    return 9;
	}
	if(_bp2 == 'T'){
	    return 11;
	}
    }


    if(_bp1 == 'T'){
	if(_bp2 == 'T'){
	    return 15;
	}
	if(_bp2 == 'G'){
	    return 14;
	}
	if(_bp2 == 'A'){
	    return 12;
	}
	if(_bp2 == 'C'){
	    return 13;
	}
    }


    cerr<<"Libgab.h allelePair2Int invalid 2 bp: "<<bp1<<" and "<<bp2<<endl;
    exit(1);

}



inline int isPotentialTransition(const char bp1,const char bp2){
    char _bp1= upper(bp1);
    char _bp2= upper(bp2);

    if(_bp1 == 'A'){
	if(_bp2 == 'G'){
	    return true;
	}
	return false;
    }

    if(_bp1 == 'C'){
	if(_bp2 == 'T'){
	    return true;
	}
	return false;
    }


    if(_bp1 == 'G'){
	if(_bp2 == 'A'){
	    return true;
	}
	return false;
    }


    if(_bp1 == 'T'){
	if(_bp2 == 'C'){
	    return true;
	}
	return false;
    }


    cerr<<"Libgab.h isPotentialTransition invalid 2 bp: "<<bp1<<" and "<<bp2<<endl;
    exit(1);

}


inline string getDateString(){
    time_t t = time(0);   // get time now
    struct tm * now = localtime( & t );
    return  
	""+
	stringify(now->tm_year + 1900)+"-"+
	zeroPad(  (now->tm_mon + 1) ,2)+"-"+
	zeroPad(  (now->tm_mday + 1) ,2);

}

inline string getTimeString(){
    time_t t = time(0);   // get time now
    struct tm * now = localtime( & t );
    return  
	""+
	zeroPad(now->tm_hour,2)+":"+
	zeroPad(now->tm_min ,2)+":"+
	zeroPad(now->tm_sec ,2);
}





/* static inline void trimWhiteSpacesBothEnds(string * str) { */
/*     stringstream trimVar; */
/*     trimVar << *str; */
/*     str->clear(); */
/*     trimVar >> *str;    */
/* } */



inline double correlation(const vector<double>& x, const vector<double>& y){
    if(x.size() == 0){
	cerr<<"Libgab.h correlation() ERROR: the size of x is zero"<<endl;
	exit(1);

    }

    if(x.size() != y.size()){
	cerr<<"Libgab.h correlation() ERROR: the size of x is not the same as the size of y"<<endl;
	exit(1);
    }

    double n  = double(x.size());
    double ex(0), ey(0),xt(0), yt(0),sxx(0),syy(0),sxy(0) ;

    for (unsigned int i = 0; i < n; i++) { 
	ex += x[i];
	ey += y[i];
    }
    /* cout<<n<<endl; */
    ex = ex/n;
    ey = ey/n;
    /* cout<<"ex " <<ex<<endl; */
    /* cout<<"ey " <<ey<<endl; */

    for (unsigned int i = 0; i < n; i++) { 
	xt = x[i] - ex;
	yt = y[i] - ey;
	/* cout<<"xt "<<xt<<endl; */
	/* cout<<"yt "<<yt<<endl; */

	sxx += xt * xt;
	syy += yt * yt;
	sxy += xt * yt;
    }

    /* cout<<"1 "<<sxx<<endl; */
    /* cout<<"2 "<<sxy<<endl; */
    /* cout<<"3 "<<syy<<endl; */

    return (sxy/(sqrt(sxx*syy)+ numeric_limits< double >::min() ));
}


inline string returnGitHubVersion(const string  programName,const string  suffixToAdd){
    //getting github version
    string directoryProgram;
    string commandPath=string(programName);
    size_t posSlash=commandPath.find_last_of("/");
    if(posSlash == string::npos){
        directoryProgram="";
    }else{
        directoryProgram=commandPath.substr(0,posSlash);
    }
    string gitFileLog=directoryProgram+"/"+suffixToAdd+"/.git/logs/HEAD";
    string gitVersion="NA";
    if(isFile(gitFileLog)){
        ifstream myFile;
        string line;
        myFile.open(gitFileLog.c_str(), ios::in);

        if (myFile.is_open()){
            while ( getline (myFile,line)){
                vector<string> vs=allTokens(line,' ');
                // Guard added: an unusual/malformed line (fewer than 2
                // space-separated fields) used to be indexed unconditionally
                // with vs[1], an out-of-bounds vector access (undefined
                // behavior) rather than just being skipped.
                if(vs.size() > 1)
                    gitVersion=vs[1];
            }
            myFile.close();

        }else{
            cerr << "Unable to open github file "<<gitFileLog<<endl;
            return "NA";
        }
    }
    return gitVersion;
}


template <typename T>
inline vector<T>  vectorDist(const vector<T> & toEvaluate){
    vector<T> toReturn;
    T m2;
    T m1;
    T m;
    if(toEvaluate.size() <=1){
	return toReturn;
    }
    //have at least 2
    m2=toEvaluate[0];
    m1=toEvaluate[1];
    if(m2>m1){
	cerr<<"libgab.h vectorDist() vector is unsorted"<<endl;
	exit(1);
    }
    toReturn.push_back( (m1-m2)  );
         
    for(unsigned int i=2;i<toEvaluate.size();i++){
	m=toEvaluate[i];
	if(m1>m){
	    cerr<<"libgab.h vectorDist() vector is unsorted"<<endl;
	    exit(1);
	}

	if( (m1-m2) < (m-m1) ){ //if m1 
	    toReturn.push_back( (m1-m2)  );
	}else{
	    toReturn.push_back( (m-m1)  );
	}
	
	m2=m1;
	m1=m;
    }

    toReturn.push_back( (m1-m2)  );    

    return toReturn;
}

inline char * getRealpath(const char *arg){
    int pathmaxtouse=1024;//under MacOS, PATH_MAX is defined to be 1024 in /usr/include/sys/syslimits.h

#ifdef PATH_MAX
    pathmaxtouse=PATH_MAX;//if the max # of bytes is a path is defined
#endif

    // NOTE: this buffer used to be a plain local array, and its address was
    // returned to the caller - a dangling pointer into an already-popped
    // stack frame (undefined behavior) the moment this function returned.
    // "thread_local static" gives it the same char* return type/contract
    // (à la strtok()/ctime(): valid until the next call on this thread) but
    // with storage that actually outlives the call.
    static thread_local vector<char> actualpath(pathmaxtouse+1);
    char * returnRealpath = realpath(arg, actualpath.data());
    return returnRealpath;
}

inline char * getENV(const char *arg){
    const char * pathEnv = getenv("PATH");
    if(pathEnv == NULL){
	return NULL; // no PATH in the environment - nothing to search
    }
    string envpath = string(pathEnv);
    vector<string> token=allTokens( envpath,':');
    for(unsigned int i=0;i<token.size();i++){
	string t=token[i]+"/"+string(arg);
	if( isFile( t )){
	    return getRealpath(t.c_str() );

	}
    }
    return NULL;
}



inline string getCWD(const char *arg){
    //string tm=string(arg);
    char * returnRealpath = getRealpath(arg);
    if(returnRealpath == NULL){
	returnRealpath=getENV(arg);
	if(returnRealpath == NULL){
	    cerr<<"libgab.h getCWD failed on  "<<arg<<endl;
	    exit(1);
	}
    }
   
    vector<string> token=allTokens( string(returnRealpath),'/');
    token.pop_back();

    if(strEndsWith(vectorToString(token,"/"),"/")){
	return vectorToString(token,"/");
    }else{
	return vectorToString(token,"/")+"/";
    }
}

inline string getHomeDir(){
    // getpwuid() returns NULL (without setting a helpful errno) when there is
    // no passwd entry for the current uid - e.g. some containers/sandboxes.
    // Dereferencing it unconditionally used to be a null-pointer crash there.
    struct passwd *pw = getpwuid(getuid());
    if(pw != NULL && pw->pw_dir != NULL){
	return string(pw->pw_dir);
    }

    const char * homeEnv = getenv("HOME");
    if(homeEnv != NULL){
	return string(homeEnv);
    }

    cerr<<"libgab.h getHomeDir() ERROR: could not determine the home directory (no passwd entry and $HOME is unset)"<<endl;
    exit(1);
}

inline string getFullPath(const string & st){
    vector<string> token=allTokens( st,'/');
    //sub the ~ for the home dir
    for(unsigned int i=0;i<token.size();i++)  
	if(token[i] == "~")  
	    token[i]=getHomeDir();
    string stT=vectorToString(token,"/");
    int pathmaxtouse=1024;//under MacOS, PATH_MAX is defined to be 1024 in /usr/include/sys/syslimits.h
    
#ifdef PATH_MAX
    pathmaxtouse=PATH_MAX;//if the max # of bytes is a path is defined
#endif
    
    vector<char> actualpath(pathmaxtouse+1);
    char * returnRealpath = realpath(stT.c_str(), actualpath.data());

    if(returnRealpath == NULL){
	cerr<<"libgab.h getFullPath failed on "<<st<<endl;
	exit(1);
    }

    if(isDirectory(actualpath.data())){
	token=allTokens( string(actualpath.data()),'/');

	if(strEndsWith(vectorToString(token,"/"),"/")){
	    return vectorToString(token,"/");
	}else{
	    return vectorToString(token,"/")+"/";
	}
    }else
	return string(actualpath.data());
}


inline pair<double,double> computeMeanSTDDEV(const vector<double> & v){
    // Guard added: previously an empty vector silently produced NaN (0/0 for
    // the mean, and size()-1 underflowing to a huge size_t for the sample
    // variance denominator); a single-element vector silently produced NaN
    // via 0/0 in the sample-variance division. Fail loudly instead, the same
    // way correlation() already validates its input size.
    if(v.size() < 2){
	cerr<<"Libgab.h computeMeanSTDDEV() ERROR: need at least 2 values to compute a sample standard deviation, got "<<v.size()<<endl;
	exit(1);
    }

    double sum = 0.0;
    for(unsigned int i=0;i<v.size();i++)
	sum += v[i];

    double m =  sum / double(v.size());

    double accum = 0.0;

    for(unsigned int i=0;i<v.size();i++)
	accum += ( (v[i] - m) * (v[i] - m) );


    double stdev = sqrt( accum / double(v.size()-1) );
    return make_pair(m,stdev);
}


inline uint64_t nChoosek( uint64_t n, uint64_t k ){
    if (k > n) return 0;
    if (k * 2 > n) k = n-k;
    if (k == 0) return 1;

#ifdef __SIZEOF_INT128__
    // Guard added: the plain uint64_t accumulation below can silently
    // overflow/wrap for large (n,k) (e.g. n=100 already exceeds 2^64 for
    // several k), returning a wrong answer with no indication whatsoever.
    // Accumulate in 128 bits (available as a GCC/Clang extension on the
    // platforms this library targets) and fail loudly - consistent with the
    // rest of this file's fail-fast style - if the true result can't fit
    // back into a uint64_t.
    unsigned __int128 result = n-k+1;
    for(uint64_t i = 2; i <= k; ++i ) {
	result *= (n-k+i);
	result /= i;
    }

    if(result > (unsigned __int128)UINT64_MAX){
	cerr<<"Libgab.h nChoosek() ERROR: C("<<n<<","<<k<<") overflows a 64-bit integer"<<endl;
	exit(1);
    }

    return (uint64_t)result;
#else
    uint64_t result = n-k+1;
    for(uint64_t i = 2; i <= k; ++i ) {
	result *= (n-k+i);
	result /= i;
    }

    return result;
#endif
}

//to convert a DNA string (A,C,G,T) of less than 32 characters to an unsigned 64 bits integer
inline uint64_t seq2uint64(string & s){
    uint64_t toreturn = 0;
    for(unsigned int i=0;i<s.size();i++){
	toreturn =	toreturn<<2 |( (s[i] == 'A')?0:((s[i] == 'C')?1:((s[i] == 'G')?2:3 ) ));
    }

    return toreturn;
}

/* template <typename T> */
/* template <typename T2> */
template<class T, class T2>
inline vector<T>  allKeysMap(const map<T,T2> & m){
    // Took a non-const reference even though it never modifies m, which
    // needlessly prevented calling this with a const map.
    vector<T> v;
    for(typename map<T,T2>::const_iterator it = m.begin();
	it != m.end(); ++it) {
	v.push_back(it->first);
    }
    return v;
}

inline int hammingDistance(string & s1,string & s2){
    if(s1.size() != s2.size()){ 	cerr<<"ERROR: the hammingDistance() function cannot be called for strings of different lengths"<<endl; 	exit(1);     }
    int substitutions=0;
    for(unsigned int i=0;i<s1.size();i++){    
	if(s1[i] != s2[i])
	    substitutions++;
    }
    return substitutions;
}

inline vector<string> splitWS(string const & tosplit) { 
    istringstream tempIS(tosplit);
    vector<string> toReturn;

    copy(istream_iterator<string>(tempIS), 
	 istream_iterator<string>(),
         back_inserter(toReturn));
 
   return toReturn;
}



inline bool isStringNatNumber(string const & totest) { 

    for(unsigned int i=0;i<totest.size();i++){
	if(!isdigit(totest[i]))
	    return false;
    }
 
   return true;
}


inline bool isDos(string const & filetotest) { 
    igzstream myfiled (filetotest.c_str(),ios::in|ios::binary);

    if (!myfiled.good()){
	cerr << "Cannot open file  "<<filetotest<<""<<endl;
	exit(1);
    }

    unsigned int maxData=10000;
    unsigned int dataSoFar=0 ;

    char toread;
    char toread2=0;

    while(myfiled.read(&toread, sizeof (char))){
	//cout<<toread<<"\t"<<int(toread)<<endl;
	if(int(toread) ==  10 ){
	    if(int(toread2) == 13){
		return true;
	    }else{
		return false;
	    }
	}
	toread2 = toread;
	dataSoFar++; // was never incremented, so the maxData scan cap never triggered

	if( dataSoFar > maxData)
	    break;
    }
    myfiled.close();




    return false;
}


inline bool isMac(string const & filetotest) { 
    igzstream myfiled (filetotest.c_str(),ios::in|ios::binary);

    if (!myfiled.good()){
	cerr << "Cannot open file  "<<filetotest<<""<<endl;
	exit(1);
    }
	
    unsigned int maxData=10000;
    unsigned int dataSoFar=0 ;

    char toread;
    char toread2=0;

    while(myfiled.read(&toread, sizeof (char))){
	//cout<<toread<<"\t"<<int(toread)<<endl;
	if(int(toread2) == 13){ 
	    if(int(toread) !=  10 ){ 
		return true; 
	    }else{
		return false;
	    }
	}

	toread2 = toread;
	dataSoFar++; // was never incremented, so the maxData scan cap never triggered

	if( dataSoFar > maxData)
	    break;
    }
    myfiled.close();


    if(int(toread2) == 13)
	return true;
    else   
	return false;
}


// Returns log10( pow(10,x)+pow(10,y) ), but does so without causing
// overflow or loss of precision.
// useful if x and y are logs of probabilities
// BEWARE: of the log base, see oplusnatl()
// log( e^x + e^y)
// log( e^x (1 + e^y/e^x) )
// log( e^x ) + log (1 + e^y/e^x) )
//        x   + log (1 + e^y/e^x) )
//        x   + log1p( e^(y-x) ) 
template <typename T>
inline T oplus( T x, T y ){
    return x > y 
        ? x + log1p( pow( 10, y-x ) ) / log(10)
        : y + log1p( pow( 10, x-y ) ) / log(10) ;
}


/* // Returns log10( pow(10,x)-pow(10,y) ), but does so without causing */
/* // overflow or loss of precision. */
/* // useful if x and y are logs of probabilities */
/* // will cause error if x<y as probabilities cannot be negative */
/* template <typename T> */
/* inline T ominus( T x, T y ){ */
/*     if(x >= y)  */
/*         return (x + log1p( -1.0*pow( 10, y-x ) ) / log(10)); */
/*     else{ */
/* 	cerr<<"ERROR in ominus attempt at substracting "<<y<<" from "<<x<<" and return the log"<<endl; */
/* 	exit(1); */
/*     }	 */
/* } */



// Returns log10( pow(10,x)+pow(10,y) ), but does so without causing
// overflow or loss of precision.
// discards x if not initialized (x=0)
// KNOWN LIMITATION (left as-is - this is the documented calling convention
// used throughout this codebase's accumulator-loop pattern, and changing the
// sentinel would break every caller relying on it): 0.0 is used as the
// "uninitialized" sentinel, which collides with a legitimate log10(1)=0
// input (i.e. a real probability of exactly 1). Only safe when callers never
// pass a genuine 0 as the first real value to accumulate.
template <typename T>
inline T oplusInit(T x,T y ){

    if( x == 0 ){ //no initialized, as log = 0 should not exist
	return y;
    }

    return x > y 
        ? x + log1p( pow( 10, y-x ) ) / log(10)
        : y + log1p( pow( 10, x-y ) ) / log(10) ;
}


// Returns log10l( powl(10,x)+powl(10,y) ), but does so without causing
// overflow or loss of precision.
template <typename T>
inline T oplusl( T x, T y ){
    return x > y 
        ? x + log1pl( powl( 10, y-x ) ) / logl(10)
        : y + log1pl( powl( 10, x-y ) ) / logl(10) ;
}



/* // Returns log10( pow(10,x)-pow(10,y) ), but does so without causing */
/* // overflow or loss of precision. */
/* // useful if x and y are logs of probabilities */
/* // will cause error if x<y as probabilities cannot be negative */
/* template <typename T> */
/* inline T ominusl( T x, T y ){ */
/*     if(x >= y)  */
/*         return (x + log1pl( -1.0*powl( 10, y-x ) ) / logl(10)); */
/*     else{ */
/* 	cerr<<"ERROR in ominus attempt at substracting "<<y<<" from "<<x<<" and return the log"<<endl; */
/* 	exit(1); */
/*     }	 */
/* } */



// Returns log10l( powl(10,x)+powl(10,y) ), but does so without causing
// overflow or loss of precision.
// discards x if not initialized (x=0)
// See the KNOWN LIMITATION note on oplusInit() above - same 0.0 sentinel caveat.
template <typename T>
inline T oplusInitl(T x,T y ){

    if( x == 0 ){ //no initialized, as log = 0 should not exist
	return y;
    }

    return x > y 
        ? x + log1pl( powl( 10, y-x ) ) / logl(10)
        : y + log1pl( powl( 10, x-y ) ) / logl(10) ;
}




// Returns log( expl(x)+expl(y) ), but does so without causing
// overflow or loss of precision.
template <typename T>
inline T oplusnatl( T x, T y ){
    return x > y 
        ? x + log1pl( expl( y-x ) ) 
        : y + log1pl( expl( x-y ) )  ;
}





/* // Returns log( expl(x)+expl(y) ), but does so without causing */
/* // overflow or loss of precision. */
/* template <typename T> */
/* inline T ominusnatl( T x, T y ){ */
/*     if(x > y) */
/*         return (x + log1pl( -1.0*expl( y-x ) )); */
/*     else{ */
/* 	cerr<<"ERROR in ominus attempt at substracting "<<y<<" from "<<x<<" and return the log"<<endl; */
/* 	exit(1); */
/*     } */
/* } */





// Returns log( expl(x)+expl(y) ), but does so without causing
// overflow or loss of precision.
// discards x if not initialized (x=0)
// See the KNOWN LIMITATION note on oplusInit() above - same 0.0 sentinel caveat.
template <typename T>
inline T oplusInitnatl(T x,T y ){

    if( x == 0 ){ //no initialized, as log = 0 should not exist
	return y;
    }

    return x > y 
        ? x + log1pl( expl( y-x ) ) 
        : y + log1pl( expl( x-y ) )  ;
}




template <typename T>
inline pair<T,T> firstAndSecondHighestVector(const vector<T> & toSearch){
    if(toSearch.size() < 2 ){
	cerr<<"Cannot call firstAndSecondVector() on an array of length "<<toSearch.size()<<endl;
	exit(1);
    }

    T fstmax;
    T sncmax;

    if(toSearch[0] > toSearch[1]){
	fstmax  = toSearch[0];
	sncmax  = toSearch[1];
    }else{
	fstmax  = toSearch[1];
	sncmax  = toSearch[0];
    }
    
    for(unsigned int i=2;i<toSearch.size();i++){
	if(toSearch[i] > fstmax ){
	    sncmax = fstmax;
	    fstmax = toSearch[i];	    
	}else{
	    if(toSearch[i] >  sncmax ){
		sncmax = toSearch[i];
	    }
	}
    }

    pair<T,T> toreturn;
    toreturn.first  = fstmax;
    toreturn.second = sncmax;
    return toreturn;
}


template <typename T>
inline pair<T,T> firstAndSecondHighestArray(const T toSearch[] ,const int size){
    if(size < 2 ){
	cerr<<"Cannot call firstAndSecondArray() on an array of length "<<size<<endl;
	exit(1);
    }


    
    T fstmax;
    T sncmax;
    if(toSearch[0] > toSearch[1]){
	fstmax  = toSearch[0];
	sncmax  = toSearch[1];
    }else{
	fstmax  = toSearch[1];
	sncmax  = toSearch[0];
    }

    for(int i=2;i<size;i++){
	if(toSearch[i] > fstmax ){
	    sncmax = fstmax;
	    fstmax = toSearch[i];	    
	}else{
	    if(toSearch[i] >  sncmax ){
		sncmax = toSearch[i];
	    }
	}
    }

    pair<T,T> toreturn;
    toreturn.first  = fstmax;
    toreturn.second = sncmax;
    return toreturn;
}

// WARNING: cmd is handed to the shell verbatim via popen() - never build it
// from unsanitized/untrusted input, or this is a command-injection vector.
inline string runCmdAndCaptureSTDOUTandSTDERR(string cmd) {//sorry for the long name
    string data="";

    const int bufferSize = 1024;
    char buffer[bufferSize];
    cmd+= " 2>&1 ";

    FILE * outstd = popen(cmd.c_str(), "r");
    if (outstd) {
	// (was "while(!feof(...))" checking fgets() separately inside - the
	// classic feof-loop anti-pattern; harmless here since the fgets()
	// return value was also checked, but this is the correct idiom)
	while (fgets(buffer, bufferSize, outstd) != NULL){
	    data+=string(buffer);
	}
	pclose(outstd);
    }else{
	cerr<<"Problem executing or reading command "<<cmd<<" exiting"<<endl;
	exit(1);
    }

    return data;
}



inline int returnOpenFileDescriptors(){
    struct stat   statFD;

    string        toReturn="";

    int fileDMAX = getdtablesize();
     
    int currentFD = 0;
    for(int i=0;i<=fileDMAX; i++ ) {
	int statusFS=fstat(i, &statFD);

	if(statusFS == -1)
	    break;
	
	//if(errno != EBADF) 
	currentFD++;	
    }
    return currentFD;
}

inline int returnOpenFileDescriptorsMax(){

    int fileDMAX = getdtablesize();
    return fileDMAX;

}


inline string returnFileDescriptorStats(){
    struct stat   statFD;
    struct rlimit rlimitFD;
    string        toReturn="";

    int fileDMAX = getdtablesize();
     
    int currentFD = 0;
    for(int i=0;i<=fileDMAX; i++ ) {
	int statusFS=fstat(i, &statFD);

	if(statusFS == -1)
	    break;
	
	//if(errno != EBADF) 
	currentFD++;	
    }
     
    toReturn+=
	"fds currently open      :\t"+stringify(currentFD)+"\t"+
	"fds max. lim            :\t"+stringify(fileDMAX)+"\t";

    getrlimit(RLIMIT_NOFILE, &rlimitFD);

    toReturn+=
	"resource currrent limit :\t"+stringify(rlimitFD.rlim_cur) +"\t"+
	"resource max limit fds  :\t"+stringify(rlimitFD.rlim_max);
    
    return toReturn;
}

inline pair<double,double> computeJackknifeConfIntervals(double S,const vector<double> & allVals){
     // Guard added: an empty allVals silently produced NaN (dividing by N=0
     // twice below) instead of a clear error.
     if(allVals.size() < 2){
	 cerr<<"Libgab.h computeJackknifeConfIntervals() ERROR: need at least 2 pseudo-values, got "<<allVals.size()<<endl;
	 exit(1);
     }

     pair<double,double> toreturn ;

     vector<double> Spseudo;
     double N= double(allVals.size());


     for(unsigned int i=0;i<allVals.size();i++){
	 Spseudo.push_back( S + (N-1.0)*(S-allVals[i]));
	 /* cout<<"ps\t"<<i<<"\t"<<Spseudo[i]<<"\t"<<allVals[i]<<"\tS="<<S<<"\t"<<(N-1.0)*( S-allVals[i])<<"\t"<<N<<endl; */
    }

    double pS=0;

    for(unsigned int i=0;i<allVals.size();i++){
        pS+=Spseudo[i];
    }
    pS=pS/N;
    /* cout<<"pS "<<pS<<endl; */
    double var=0;
    for(unsigned int i=0;i<allVals.size();i++){
        var+= ( pow( (Spseudo[i] - pS),2.0) );
    }
    var =var
        /
        (N-1.0) ;
    /* cout<<"var "<<var<<endl; */

    double sqrtVarDivN= sqrt(var/N);
    /* cout<<"sq var "<<sqrtVar<<endl; */
    /* cout<<"err "<<1.96*sqrtVar<<endl; */

    toreturn.first  = pS-1.96*sqrtVarDivN;
    toreturn.second = pS+1.96*sqrtVarDivN;
    /* pair<double,double> tempV=computeMeanSTDDEV(allVals); */
    /* //double sqrtVar= sqrt(var); */

    /* toreturn.first  = S-1.96*tempV.second; */
    /* toreturn.second = S+1.96*tempV.second; */

    return toreturn;
}



//taken from http://stackoverflow.com/questions/2844817/how-do-i-check-if-a-c-string-is-an-int
inline bool isInteger(const std::string & s){
   if(s.empty() || ((!isdigit(s[0])) && (s[0] != '-') && (s[0] != '+')))
       return false ;
   char * p ;
   errno = 0;
   strtol(s.c_str(), &p, 10) ;

   // Guard added: strtol()'s overflow signal (errno==ERANGE) used to be
   // ignored, so a numeric string too large to fit in a `long` (e.g. dozens
   // of digits) was reported as "a valid integer" even though it can't
   // actually be represented - a caller such as compare2Chrs() would then
   // parse it into a plain `int` and silently get a garbage/wrapped value.
   if(errno == ERANGE)
       return false;

   return (*p == 0) ;
}


//Procedure to compare chromosome names returns 
// -1 if chr1<chr2
//  0 if both chromosomes are equal
//  1 if chr1>chr2
inline int compare2Chrs(const string & chr1,const string & chr2){

    /* cout<<chr1<<"\t"<<chr2<<endl; */

    if(chr1==chr2)
	return 0;
    
    //try to convert chr1 to int

    istringstream i1(chr1);
    int           chr1int;
    bool is1anint = isInteger(chr1);
    if(is1anint)
	(i1 >> chr1int);//if worked

    istringstream i2(chr2);
    int           chr2int;
    bool is2anint = isInteger(chr2);
    if(is2anint)
	(i2 >> chr2int);//true if worked, false otherwise

    if( is1anint &&   is2anint){
	if(chr1int<chr2int)
	    return -1;
	if(chr1int>chr2int)
	    return  1;
    }

    //we imagine with 1000 Genomes, the 1..22 come before the rest MT etc
    if(!is1anint &&  is2anint){
	return   1;
    }

    //we imagine with 1000 Genomes, the 1..22 come before the rest
    if( is1anint &&  !is2anint){
	return  -1;
    }

    //we imagine with 1000 Genomes, the 1..22 come before the rest
    if( !is1anint && !is2anint){
	unsigned int commonPrefixLength=0;
	unsigned int minSize = min( chr1.size() ,chr2.size() );

	for(commonPrefixLength=0;commonPrefixLength<minSize;commonPrefixLength++){
	    if( chr1[commonPrefixLength] != chr2[commonPrefixLength] ){
		break;
	    }else{
		//just capture the common letters
		if( isdigit(chr1[commonPrefixLength] ) )
		    break;
	    }

	}
	
	if(commonPrefixLength == 0) { //no common prefix
	    if(chr1<chr2)
		return -1;
	    if(chr1>chr2)
		return  1;
	}else{
	    string chr1_ = chr1.substr(commonPrefixLength);
	    string chr2_ = chr2.substr(commonPrefixLength);
	    //cout<<chr1_<<"#"<<chr2_<<endl;

	    istringstream i1_(chr1_);
	    is1anint = isInteger(chr1_);
	    if(is1anint)
		(i1_ >> chr1int);//true if worked, false otherwise

	    istringstream i2_(chr2_);
	    is2anint = isInteger(chr2_);
	    if(is2anint)
		(i2_ >> chr2int);//true if worked, false otherwise


	    if( is1anint &&   is2anint){
		// BUG FIX: this used to compare chr1_/chr2_ as plain strings
		// whenever their first character differed (e.g. "10" vs "2"),
		// which sorts lexicographically ('1' < '2') rather than
		// numerically - so compare2Chrs("chr10","chr2") used to
		// incorrectly return -1 (chr10 "less than" chr2). chr1int and
		// chr2int were already parsed above for exactly this purpose;
		// use them instead of reinventing numeric comparison via
		// string-length heuristics.
		if(chr1int < chr2int)
		    return -1;
		if(chr1int > chr2int)
		    return  1;
		// numerically equal (e.g. differing leading zeros, "01" vs "1") - treat as equal.
		return 0;
	    }

	    //we imagine with 1000 Genomes, the 1..22 come before the rest MT etc
	    if(!is1anint &&  is2anint){
		return   1;
	    }

	    //we imagine with 1000 Genomes, the 1..22 come before the rest
	    if( is1anint &&  !is2anint){
		return  -1;
	    }

	    //we imagine with 1000 Genomes, the 1..22 come before the rest
	    if( !is1anint && !is2anint){
		//cout<<chr1_<<"#"<<chr2_<<endl;

		if(chr1_.size() < chr2_.size() ){
		    return -1;
		}else{
		    if(chr1_.size() > chr2_.size() ){
			return 1;
		    }else{	
			if(chr1_<chr2_)
			    return -1;
			if(chr1_>chr2_)
			    return  1;
		    }
		}
	    }



	    /* cerr<<"Invalid state#1 in compare2Chrs()"<<endl; */
	    /* exit(1); */

	    //return compare2Chrs(chr1_,chr2_);
	}
    }



    cerr<<"Invalid state#1 in compare2Chrs()"<<endl;
    exit(1);

}



inline bool cmp2Chrs(const string & a,const string & b){
    int res = compare2Chrs(a,b);
    return (res == -1 );
}


inline char dinucleotide2uipac(const char & b1_,const char & b2_){
    char b1;
    char b2;

    if(b1_ < b2_){
	b1=upper(b1_);
	b2=upper(b2_);
    }else{
	b1=upper(b2_);
	b2=upper(b1_);
    }

    if(b1 == 'A'){

	if(b2 == 'A')
	    return 'A';
	if(b2 == 'C')
	    return 'M';
	if(b2 == 'G')
	    return 'R';
	if(b2 == 'T')
	    return 'W';       

    }

    if(b1 == 'C'){

	if(b2 == 'C')
	    return 'C';
	if(b2 == 'G')
	    return 'S';
	if(b2 == 'T')
	    return 'Y';       
    }

    if(b1 == 'G'){

	if(b2 == 'G')
	    return 'G';       
	if(b2 == 'T')
	    return 'K';       
    }

    if(b1 == 'T'){
	if(b2 == 'T')
	    return 'T';       
		    
    }

    cerr<<"libgab.h dinucleotide2uipac() Invalid bases "<<b1_<<" "<<b2_<<endl;
    exit(1);

}

//taken from http://www.masaers.com/2013/10/08/Implementing-Poisson-pmf.html
inline double poisson_pmf(const double k, const double lambda) {
    double lgamk = lgamma(k + 1.0);
    double lgam  = log(lambda);
    
    return exp(k*lgam-lgamk-lambda);
}

inline long double poisson_pmfl(const long double k, const long double lambda) {
    double lgamkl = lgammal(k + 1.0);
    double lgaml  = logl(lambda);
    
    return expl(k*lgaml-lgamkl-lambda);
}


// had problems
/* template <typename T> */
/* string thousandSeparator(const T i){ */
/*     stringstream s; */
/*     s.imbue(std::locale("en_US.UTF-8")); */
/*     s << i; */
/*     return s.str(); */
/* } */


template <typename T>
string thousandSeparator(const T i){
    
    if( !isInt(stringify(i)) ){
	cerr<<"ERROR: Cannot add thousandSeparator to non-integer "<<i<<endl;
	exit(1);
    }

    stringstream s;
    string       s_;
    string       sToReturn="";
    s << i; 
    s_ = s.str();

    size_t l=0;
    for(int i=int(s_.size()-1);i>=0;i--){

	sToReturn=s_[i]+sToReturn;
	if( (l%3)==2 && l!=0 && i!=0){
	    sToReturn=","+sToReturn;
	}

	l++;
    }
    
    return sToReturn;
}

//taken from https://stackoverflow.com/questions/14539867/how-to-display-a-progress-indicator-in-pure-c-c-cout-printf
inline void printprogressBarCerr(float progress){
    int barWidth = 70;

    cerr << "[";
    int pos = barWidth * progress;
    for (int i = 0; i < barWidth; ++i) {
	if (i < pos)
	    cerr << "=";
	else
	    if (i == pos)
		cerr << ">";
	    else
		cerr << " ";
	
    }
    cerr << "] " << int(progress * 100.0) << " %\r";
    cerr.flush();
}


//removes digits and dots at the end
inline string removeDigitsDots(const string s){
    string toreturn="";
    bool foundNondgdot=false;
    for(int i=int(s.size()-1);i>-1;i--){
	if( isdigit(s[i]) || (s[i] == '.')){
	    if(foundNondgdot) 	    toreturn = s[i]+toreturn;//we add chars once we found a non digit and dot
	}else{
	    foundNondgdot=true;
	    toreturn = s[i]+toreturn;
	}
    }

    return toreturn;
}

//ghdir contains the .git directory
inline string determineGHTag(const string  programName,const string  suffixToAdd){

    string directoryProgram;
    string commandPath=string(programName);
    size_t posSlash=commandPath.find_last_of("/");
    if(posSlash == string::npos){
        directoryProgram="";
    }else{
        directoryProgram=commandPath.substr(0,posSlash);
    }
//string gitFileLog=directoryProgram+"/"+suffixToAdd+"/.git/logs/HEAD";

    ifstream myFileLog;
    string line;
    string gitFileLog = directoryProgram+"/"+suffixToAdd+"/.git/ORIG_HEAD";
    string gitCMT;
    myFileLog.open(gitFileLog.c_str(), ios::in);
    
    if (myFileLog.is_open()){
	while ( getline (myFileLog,line)){
	    gitCMT=line;
	}
	myFileLog.close();	
    }else{
	cerr << "Unable to open github file "<<gitFileLog<<endl;
	return "NA";
    }

    ifstream myFileTag;
    string gitVersion="NA";
    string gitFileTag = directoryProgram+"/"+suffixToAdd+"/.git/packed-refs";
    myFileTag.open(gitFileTag.c_str(), ios::in);
    
    if (myFileTag.is_open()){
	while ( getline (myFileTag,line)){
	    vector<string> vs=allTokens(line,' ');
	    // Guard added: vs[1] used to be indexed unconditionally once
	    // vs[0] matched, an out-of-bounds access (undefined behavior) if
	    // a line had no second field.
	    if(vs.size() > 1 && vs[0] == gitCMT){
		gitVersion=vs[1];
	    }
	}
	myFileTag.close();	
    }else{
	cerr << "Unable to open github file "<<gitFileTag<<endl;
	return "NA";
    }

    string rt="refs/tags/";
    if(strBeginsWith(gitVersion,rt)){
	gitVersion=gitVersion.substr(rt.length(),gitVersion.length());
    }
    return gitVersion;
}


#endif


