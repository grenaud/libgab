/*
 * BamFunctions
 * Date: Feb-04-2020 
 * Author : Gabriel Renaud gabriel.reno [at sign here] gmail.com
 *
 */

#ifndef BamFunctions_h
#define BamFunctions_h

// This header used to have no standard-library includes of its own at all,
// relying entirely on whatever the including .cpp happened to pull in first
// (in practice, always libgab.h) for <string>/<iostream>/std::sort. That
// makes it fail to compile the moment it's included on its own, or in any
// order other than the one accident of history that happened to work.
#include <string>
#include <iostream>
#include <algorithm>

using namespace std;


#define bam_is_reverse(b)     (((b)->core.flag&BAM_FREVERSE)    != 0)
#define bam_is_unmapped(b)    (((b)->core.flag&BAM_FUNMAP)      != 0)
#define bam_is_paired(b)      (((b)->core.flag&BAM_FPAIRED)     != 0)
#define bam_is_propaired(b)   (((b)->core.flag&BAM_FPROPER_PAIR) != 0)
#define bam_is_read1(b)       (((b)->core.flag&BAM_FREAD1)      != 0)

#define bam_is_qcfailed(b)    (((b)->core.flag&BAM_FQCFAIL)     != 0)
#define bam_is_rmdup(b)       (((b)->core.flag&BAM_FDUP)        != 0)
#define bam_is_sec(b)         (((b)->core.flag&BAM_FSECONDARY)        != 0)
#define bam_is_supp(b)        (((b)->core.flag&BAM_FSUPPLEMENTARY)    != 0)

#define bam_is_failed(b)      ( bam_is_qcfailed(b) || bam_is_rmdup(b) || bam_is_sec(b) || bam_is_supp(b) )

#define bam_mqual(b)          ((b)->core.qual)
#define bam_isize(b)          ((b)->core.isize)
#define bam_lqseq(b)          ((b)->core.l_qseq)

#define bam_get_size_aux(b)   ((b)->l_data-(((b)->core.n_cigar<<2) + (b)->core.l_qname + (((b)->core.l_qseq + 1)>>1) + (b)->core.l_qseq))
//#define bam_get_size_aux(b)   ((b)->l_data-(((b)->core.n_cigar<<2) + (b)->core.l_qname + (((b)->core.l_qseq + 1)>>1) + (b)->core.l_qseq))



#if HTS_ALLOW_UNALIGNED != 0 && ULONG_MAX == 0xffffffffffffffff

// Macro that operates on 64-bits at a time.
#define COPY_MINUS_N(to,from,n,l,failed)                        \
    do {                                                        \
        uint64_u *from8 = (uint64_u *)(from);                   \
        uint64_u *to8 = (uint64_u *)(to);                       \
        uint64_t uflow = 0;                                     \
        size_t l8 = (l)>>3, i;                                  \
        for (i = 0; i < l8; i++) {                              \
            to8[i] = from8[i] - (n)*0x0101010101010101UL;       \
            uflow |= to8[i];                                    \
        }                                                       \
        for (i<<=3; i < (l); ++i) {                             \
            to[i] = from[i] - (n);                              \
            uflow |= to[i];                                     \
        }                                                       \
        failed = (uflow & 0x8080808080808080UL) > 0;            \
    } while (0)

#else

// Basic version which operates a byte at a time
#define COPY_MINUS_N(to,from,n,l,failed) do {                \
        uint8_t uflow = 0;                                   \
        for (i = 0; i < (l); ++i) {                          \
            (to)[i] = (from)[i] - (n);                       \
            uflow |= (uint8_t) (to)[i];                      \
        }                                                    \
        failed = (uflow & 0x80) > 0;                         \
    } while (0)

#endif

extern "C" {
    //#include "tabix.h"
    //#include "bam.h"
#include "htslib/sam.h"
#include "htslib/bgzf.h"
#include "bam.h"

#include "samtools.h"
#include "sam_opts.h"
#include "bedidx.h"

}

// (This used to repeat, byte-for-byte, the entire bam_is_*/COPY_MINUS_N
// macro block already defined above - a copy-paste duplicate that triggered
// a "COPY_MINUS_N redefined" warning on every build. Removed.)

inline bool hasTag(const bam1_t    *al,const string & tag){
    // BUG FIX: bam_aux_get() returns a pointer *into the bam1_t record's own
    // data buffer, not separately-allocated memory - it was never obtained
    // via `new`. The old code below called `delete(rgtag)` on it anyway:
    // undefined behavior (a mismatched allocator call) that also corrupted
    // the very read record being queried, since that memory is the record's
    // live aux data, not a temporary the caller owns.
    uint8_t *rgtag = bam_aux_get(al,tag.c_str());
    if(rgtag){
        return true;
    }else
        return false;        
}

inline void getSeq(const bam1_t * al,string * strseq){
    uint8_t * s = bam_get_seq(al);
    //if (ks_resize(str, str->l+2+2*c->l_qseq) < 0) goto mem_err;
    //char *cp = str->s + str->l;
    strseq->resize(al->core.l_qseq);
    int lq2 = (al->core.l_qseq / 2);
    int i;
    for(i=0;i<lq2;i++){
        uint8_t b = s[i];
        strseq->at(i*2+0) = "=ACMGRSVTWYHKDBN"[b>>4];
        strseq->at(i*2+1) = "=ACMGRSVTWYHKDBN"[b&0xf];
    }
    
    for(i*=2;i<(al->core.l_qseq); ++i){ 
        strseq->at(i) = "=ACMGRSVTWYHKDBN"[ bam_seqi(s, i) ];
    }
}

inline void getQual(const bam1_t * al,string * strqual){
    uint8_t *  s = bam_get_qual(al);
    // BUG FIX: when quality scores are absent (htslib's convention: first
    // byte is 0xff), this used to still resize() the string to the read's
    // full length *before* only ever writing a single '*' into position 0 -
    // leaving the rest of the string filled with '\0' bytes rather than
    // producing the intended one-character "*" string.
    if (s[0] == 0xff) {
        *strqual = "*";
        return;
    }
    strqual->resize(al->core.l_qseq);
    for (int i = 0; i < al->core.l_qseq; ++i)
        strqual->at(i)=s[i]+33;
}

inline void addTagi(bam1_t    *al,const string & tag,const int32_t val){
    
    bam_aux_append(al, tag.c_str(), 'i', 4, (uint8_t*)(&val));

}

inline void addTaga(bam1_t    *al,const string & tag,const char val){
    // BUG FIX: the SAM/BAM spec's aux type code for "single printable
    // character" is 'A' (uppercase) - this used to pass lowercase 'a', which
    // isn't a recognized type code at all. htslib's own aux-scanning
    // functions (used internally by bam_aux_get()/bam_aux_next(), and by SAM
    // serialization) can't compute the size of an unrecognized type and
    // treat it as corrupt data - so this one call didn't just write a bad
    // tag, it broke *every* subsequent bam_aux_get() lookup for *any* tag on
    // that read (confirmed: "[E::bam_aux_get] Corrupted aux data"), and
    // likely broke writing the record back out to SAM/BAM too.
    bam_aux_append(al, tag.c_str(), 'A', 1, (uint8_t*)(&val));
}

inline void addTagZ(bam1_t    *al,const string & tag,const string & val){
    bam_aux_append(al, tag.c_str(), 'Z', (val.size()+1), (uint8_t*)(val.c_str()));
}

inline string getTagZ(bam1_t    *al,const string & tag){

    uint8_t *rettag = bam_aux_get(al,tag.c_str());

    if(rettag){
        // BUG FIX: bam_aux_get() returns a pointer to the aux field's *type*
        // byte, not the start of the string value - the value itself starts
        // one byte later. Constructing the string directly from `rettag`
        // (as the old code did) silently prepended that type character (e.g.
        // 'Z') to every tag value ever read. bam_aux2Z() is htslib's own
        // accessor for exactly this, and also validates the tag is actually
        // a string type.
        char * val = bam_aux2Z(rettag);
        if(val == NULL){
            cerr<<"BamFunctions.h getTagZ() tag "<<tag<<" for read "<<bam_get_qname(al)<<" is not a string ('Z') tag"<<endl;
            exit(1);
        }
        return string(val);
    }else{
        cerr<<"Cannot get tag"<<tag<<" for read "<<bam_get_qname(al)<<endl;
        exit(1);
    }

}

// Sorts the characters of a string and collapses runs of equal characters
// down to one, i.e. returns the sorted set of distinct characters present.
//
// This used to be an external, project-specific helper of the same name
// that BamFunctions.h referenced without ever declaring or defining -
// meaning this header failed to compile the instant anything tried to use
// editZQTag(), unless the including project happened to separately define
// its own `sortUniqueChar` first (true only for one of the many projects
// that vendor this file). This self-contained replacement also fixes a bug
// in that external version: it used a magic sentinel character to mean "no
// previous character seen yet", which broke whenever that sentinel
// character legitimately appeared in the input.
inline string sortUniqueChar(const string & v){
    string sorted = v;
    sort(sorted.begin(), sorted.end());
    string toReturn;
    for(size_t i=0;i<sorted.size();i++){
        if(toReturn.empty() || toReturn.back() != sorted[i]){
            toReturn += sorted[i];
        }
    }
    return toReturn;
}

inline void editZQTag(bam1_t    *al,const char code){

    uint8_t *rettag = bam_aux_get(al,"ZQ");

    if(rettag){//has zq
        // Same bam_aux2Z() fix as getTagZ() above.
        char * val = bam_aux2Z(rettag);
        string zqtag = (val != NULL) ? string(val) : string("");
        int deltag = bam_aux_del(al, rettag); //bam_aux_get(b,"RG"));

        if(deltag){
            cerr<<"Cannot remove tag"<<endl;
            exit(1);
        }
        // BUG FIX: the new `code` was never actually appended to the
        // existing tag value here - this branch used to just re-sort and
        // write back whatever was already there, silently discarding the
        // very edit the caller asked for whenever a ZQ tag already existed.
        zqtag += code;
        zqtag=sortUniqueChar(zqtag);
        addTagZ(al,"ZQ",zqtag);

    }else{
        // BUG FIX: this used to write the first code via addTaga(), storing
        // ZQ as a single-character 'A'-type tag - but every later call (the
        // branch above) rewrites it as a 'Z'-type *string* via addTagZ().
        // The same logical tag ended up with two incompatible on-disk
        // representations depending on call order, so getTagZ() (or any
        // other string-based tag reader, e.g. every other tool in this
        // codebase's ecosystem, which always treats ZQ as a string) would
        // fail to read a ZQ tag that had only ever been set once. Always
        // write it as a one-character string instead, matching every other
        // branch and every other consumer of this tag.
        addTagZ(al,"ZQ",string(1,code));
    }


}

inline void removeTag(bam1_t  *al,const string & tag){

    uint8_t *rettag = bam_aux_get(al,tag.c_str());

    if(rettag!=NULL){
        int deltag = bam_aux_del(al, rettag);//bam_aux_get(b,"RG"));

        if(deltag){
            cerr<<"Cannot remove tag"<<endl;
            exit(1);
        }else{
            //fine
        }
    }else{
        //nothing to do
    }
    
}


// REMOVED: a second `removeTag(qname, seqtoadd, qualtoadd)` overload used to
// live here. Despite its name it didn't remove a tag at all - it built a
// brand new bam1_t record from scratch, copying aux data from a variable `b`
// that this function never declared or took as a parameter. That alone made
// it a hard compile error (undeclared identifier, plus `return n;` from a
// function declared to return void) the moment this header was included
// anywhere - confirmed by trying to compile it, and by grepping every
// project known to vendor a copy of this file for a caller: there were none,
// anywhere. Even a "completed" version (guessing the missing `bam1_t *b`
// parameter) would still have shipped two more independent bugs: it
// allocated al->data with `new uint8_t[...]` although htslib's bam_destroy1()
// frees a bam1_t's data with `free()` (a mismatched allocator - undefined
// behavior on destruction), and it copied an unrelated record's m_data
// (buffer capacity bookkeeping) onto the new, differently-sized allocation,
// which could make later htslib calls believe the buffer has more room than
// it actually does. Rather than ship a guessed-at fix for dead code with
// three independent bugs, it was deleted; nothing else in the codebase
// depended on it.

/* class BamFunctions{ */
/* private: */

/* public: */
/* BamFunctions(); */
/* BamFunctions(const BamFunctions & other); */
/* ~BamFunctions(); */
/* BamFunctions & operator= (const BamFunctions & other); */

/* }; */
#endif
