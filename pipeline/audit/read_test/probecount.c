/* probecount: count exact occurrences (both strands, overlapping matches included) of a set of probes in reads or in a
 * genome. Probes: TSV "id<TAB>sequence" (A/C/G/T only, length >= K). Input on stdin: FASTQ (default) or FASTA (-a).
 * Output: "id<TAB>count" for every probe, then "#reads/#bases" lines. A probe and its reverse complement share a counter.
 * Method: 2-bit rolling hash of every K-mer of the input (K=31); probes are indexed by their first K bases (forward and
 * reverse-complement versions are separate index entries); a seed hit is verified by comparing the rest of the probe.
 * With -n N the program stops after N reads (FASTQ input only), so that a part of a file can be named exactly.
 * With -U the input is an interleaved paired FASTQ (mate 1, mate 2, mate 1, ...) and duplicate read pairs are counted
 * once per probe: a pair is identified by the first 40 bases of its two mates (in either order), which is what PCR and
 * optical duplicates share. Libraries that were amplified a lot (Hi-C) need this: a slippage error of one molecule in a
 * repeat would otherwise count as several reads. Above UCAP distinct pairs of one probe (high-copy sequence) duplicates
 * are no longer removed. -r FILE writes the counts without duplicate removal as well.
 * Usage: probecount [-a] [-U] [-r raw_counts_file] [-c checkpoint_file] [-n max_reads] probes.tsv < input > counts.tsv
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define K 31
typedef struct { char *seq; int len; int counter; int next; } pat_t;
static pat_t *pats; static int npat = 0, cappat = 0;
static char **ids; static long *counts; static int nid = 0;
static uint64_t *hkeys; static int *hvals; static uint64_t hsize, hmask;
#define UCAP 2000
static int uniq = 0; static long *raw = NULL; static uint64_t pairsig = 0;
static uint64_t *useen = NULL; static uint64_t ucap = 0, un = 0;      /* set of (probe, read pair) seen */
static inline int code(char c){ switch(c){case 'A':case 'a':return 0;case 'C':case 'c':return 1;case 'G':case 'g':return 2;case 'T':case 't':return 3;default:return -1;} }
static inline uint64_t mix(uint64_t x){ x ^= x >> 33; x *= 0xff51afd7ed558ccdULL; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL; x ^= x >> 33; return x; }
static void addpat(const char *s, int len, int counter){
  if (npat == cappat){ cappat = cappat ? cappat*2 : 1024; pats = realloc(pats, cappat*sizeof(pat_t)); }
  pats[npat].seq = malloc(len+1); memcpy(pats[npat].seq, s, len); pats[npat].seq[len]=0; pats[npat].len=len; pats[npat].counter=counter; pats[npat].next=-1; npat++;
}
static void revcomp(const char *s, int len, char *o){ for(int i=0;i<len;i++){ char c=s[len-1-i]; o[i]= c=='A'?'T': c=='C'?'G': c=='G'?'C':'A'; } o[len]=0; }
static uint64_t seed(const char *s){ uint64_t k=0; for(int i=0;i<K;i++) k=(k<<2)|(uint64_t)code(s[i]); return k; }
static void build(void){
  hsize = 1; while (hsize < (uint64_t)npat*4) hsize <<= 1; hmask = hsize-1;
  hkeys = malloc(hsize*sizeof(uint64_t)); hvals = malloc(hsize*sizeof(int));
  for (uint64_t i=0;i<hsize;i++) hvals[i] = -1;
  for (int p=0;p<npat;p++){
    uint64_t k = seed(pats[p].seq), h = mix(k) & hmask;
    while (hvals[h] != -1 && hkeys[h] != k) h = (h+1) & hmask;
    if (hvals[h] == -1){ hkeys[h]=k; hvals[h]=p; } else { pats[p].next = hvals[h]; hvals[h] = p; }
  }
}
static int seen_before(uint64_t key){
  if (!key) key = 1;
  if (un * 2 >= ucap){                                               /* grow */
    uint64_t ncap = ucap ? ucap * 2 : (1ULL << 22), *nt = calloc(ncap, sizeof(uint64_t));
    for (uint64_t i = 0; i < ucap; i++) if (useen[i]){ uint64_t h = mix(useen[i]) & (ncap - 1); while (nt[h]) h = (h + 1) & (ncap - 1); nt[h] = useen[i]; }
    free(useen); useen = nt; ucap = ncap;
  }
  uint64_t h = mix(key) & (ucap - 1);
  while (useen[h]){ if (useen[h] == key) return 1; h = (h + 1) & (ucap - 1); }
  useen[h] = key; un++; return 0;
}
static uint64_t sig40(const char *s, long n){                        /* hash of the first 40 bases of a read */
  uint64_t h = 1469598103934665603ULL; long m = n < 40 ? n : 40;
  for (long i = 0; i < m; i++){ char c = s[i]; if (c >= 'a') c -= 32; h = (h ^ (uint64_t)c) * 1099511628211ULL; }
  return mix(h);
}
static void scan(const char *s, long n){
  uint64_t k = 0, kmask = (K==32) ? ~0ULL : ((1ULL<<(2*K))-1); int valid = 0;
  for (long i=0;i<n;i++){
    int c = code(s[i]);
    if (c < 0){ valid = 0; k = 0; continue; }
    k = ((k<<2)|(uint64_t)c) & kmask; if (++valid < K) continue;
    uint64_t h = mix(k) & hmask;
    while (hvals[h] != -1 && hkeys[h] != k) h = (h+1) & hmask;
    if (hvals[h] == -1) continue;
    long start = i-K+1;
    for (int p = hvals[h]; p != -1; p = pats[p].next){
      int len = pats[p].len;
      if (start+len > n) continue;
      const char *a = s+start+K, *b = pats[p].seq+K; int ok = 1;
      for (int j=0;j<len-K;j++){ char x=a[j]; if (x>='a') x-=32; if (x!=b[j]){ ok=0; break; } }
      if (ok){
        int c = pats[p].counter;
        if (!uniq) counts[c]++;
        else { raw[c]++; if (counts[c] >= UCAP || !seen_before(mix(pairsig ^ ((uint64_t)(c + 1) * 0x9E3779B97F4A7C15ULL)))) counts[c]++; }
      }
    }
  }
}
static void dump(FILE *f, long nreads, long nbases){
  for (int i=0;i<nid;i++) fprintf(f, "%s\t%ld\n", ids[i], counts[i]);
  fprintf(f, "#reads\t%ld\n#bases\t%ld\n", nreads, nbases);
}
int main(int argc, char **argv){
  int fasta = 0, a = 1; const char *ck = NULL, *rawfile = NULL; long maxreads = 0;
  while (a < argc && argv[a][0]=='-'){ if (!strcmp(argv[a],"-a")) fasta=1; else if (!strcmp(argv[a],"-U")) uniq=1; else if (!strcmp(argv[a],"-r")) rawfile=argv[++a]; else if (!strcmp(argv[a],"-c")) ck=argv[++a]; else if (!strcmp(argv[a],"-n")) maxreads=atol(argv[++a]); a++; }
  if (a >= argc){ fprintf(stderr,"usage: probecount [-a] [-U] [-r raw_counts] [-c checkpoint] [-n max_reads] probes.tsv < input\n"); return 1; }
  FILE *fp = fopen(argv[a],"r"); if(!fp){perror("probes");return 1;}
  char *line = NULL; size_t cap = 0; ssize_t len; int capid = 0;
  char *rc = malloc(1<<16);
  while ((len = getline(&line,&cap,fp)) > 0){
    while (len>0 && (line[len-1]=='\n'||line[len-1]=='\r')) line[--len]=0;
    char *tab = strchr(line,'\t'); if(!tab) continue; *tab=0; char *s = tab+1; int sl = strlen(s);
    int ok = sl >= K; for (int i=0;i<sl && ok;i++) if (code(s[i])<0) ok=0;
    if (nid == capid){ capid = capid?capid*2:1024; ids = realloc(ids,capid*sizeof(char*)); counts = realloc(counts,capid*sizeof(long)); }
    ids[nid] = strdup(line); counts[nid] = ok ? 0 : -1;
    if (ok){ for(int i=0;i<sl;i++) if(s[i]>='a') s[i]-=32; addpat(s,sl,nid); revcomp(s,sl,rc); if (strcmp(rc,s)) addpat(rc,sl,nid); }
    nid++;
  }
  fclose(fp); build();
  fprintf(stderr,"probes %d, index entries %d\n", nid, npat);
  long nreads = 0, nbases = 0;
  if (uniq){                                 /* interleaved pairs; each (probe, pair) counted once */
    raw = calloc(nid, sizeof(long)); for (int i = 0; i < nid; i++) if (counts[i] < 0) raw[i] = -1;
    char *l2 = NULL, *s1 = NULL; size_t c2 = 0, cs1 = 0; ssize_t n1 = 0, n2; long ln = 0, npairs = 0;
    while ((len = getline(&line,&cap,stdin)) > 0){
      int w = ln++ & 7;                      /* 8 lines per pair: sequences are lines 1 and 5 */
      if (w != 1 && w != 5) continue;
      while (len>0 && (line[len-1]=='\n'||line[len-1]=='\r')) len--;
      if (w == 1){ if ((size_t)len + 1 > cs1){ cs1 = len + 1; s1 = realloc(s1, cs1); } memcpy(s1, line, len); n1 = len; continue; }
      n2 = len; l2 = line; (void)c2;
      uint64_t a1 = sig40(s1, n1), a2 = sig40(l2, n2);
      pairsig = a1 < a2 ? mix(a1 * 31 + a2) : mix(a2 * 31 + a1);
      scan(s1, n1); scan(l2, n2); nreads += 2; nbases += n1 + n2; npairs++;
      if (ck && (npairs % 2500000) == 0){ FILE *f=fopen(ck,"w"); if(f){ dump(f,nreads,nbases); fclose(f);} }
      if (maxreads && nreads >= maxreads) break;
    }
    if (rawfile){ FILE *f = fopen(rawfile, "w"); if (f){ for (int i=0;i<nid;i++) fprintf(f, "%s\t%ld\n", ids[i], raw[i]); fprintf(f, "#reads\t%ld\n#bases\t%ld\n", nreads, nbases); fclose(f); } }
    fprintf(stderr, "pairs %ld, distinct (probe, pair) matches %lu\n", npairs, (unsigned long)un);
  } else if (!fasta){
    long ln = 0;
    while ((len = getline(&line,&cap,stdin)) > 0){
      if ((ln++ & 3) != 1) continue;
      while (len>0 && (line[len-1]=='\n'||line[len-1]=='\r')) len--;
      scan(line,len); nreads++; nbases += len;
      if (ck && (nreads % 5000000) == 0){ FILE *f=fopen(ck,"w"); if(f){ dump(f,nreads,nbases); fclose(f);} }
      if (maxreads && nreads >= maxreads) break;
    }
  } else {
    char *buf = NULL; size_t bcap = 0, bl = 0;
    while (1){
      len = getline(&line,&cap,stdin);
      if (len <= 0 || line[0]=='>'){
        if (bl){ scan(buf,bl); nreads++; nbases += bl; bl = 0; }
        if (len <= 0) break; continue;
      }
      while (len>0 && (line[len-1]=='\n'||line[len-1]=='\r')) len--;
      if (bl+len+1 > bcap){ bcap = (bl+len+1)*2; buf = realloc(buf,bcap); }
      memcpy(buf+bl,line,len); bl += len;
    }
  }
  dump(stdout,nreads,nbases);
  return 0;
}
