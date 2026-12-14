/* hifiscan: which allele do long accurate reads (PacBio HiFi) carry at each target site?
 *
 * A target is a variable stretch of the v6 assembly between two anchors: the 31 bases before it and the 31 bases
 * after it (both from v6). In every read the program looks for the left anchor followed by the right anchor (or
 * their reverse complements in the opposite order) within the allowed distance, and reports the sequence between
 * them: "6" when it is the v6 allele, "5" when it is the v5 allele, otherwise the sequence itself.
 *
 * Tags place a read on the v6 assembly. A tag is a 31-mer that occurs exactly once in v6. For every observation the
 * program counts the tags of the read that lie where they must lie if the read comes from the locus of the target
 * (same sequence, same strand, expected distance to the site; tolerance 40 bp + 2 % of the distance) and the tags of
 * the read that do not. A read with several consistent tags comes from the locus; a read with none, and with tags
 * of another place, comes from another copy of the sequence.
 *
 * Input files (whitespace-separated, "-" for an empty sequence):
 *   targets: id  v6_sequence_index  start_of_the_variable_stretch_in_v6  left_anchor  right_anchor  v6_allele
 *            v5_allele  largest_length_between_the_anchors_to_report
 *   tags:    v6_sequence_index  position  31-mer
 * The program also counts how many tags the read should contain if it comes from that locus (tags of v6 inside the
 * stretch of v6 that the read would cover), so that a read that shares only part of the locus can be recognised.
 *
 * Input files (see above; the tags must be sorted by sequence index and position).
 * Reads on stdin, one sequence per line. Output on stdout:
 *   one line per observation with at least one consistent tag:
 *     target id <tab> strand of the read <tab> consistent tags <tab> other tags <tab> expected tags <tab> allele
 *   at the end, one line per target for the observations without any consistent tag (reads of other copies of the
 *   sequence, of the organelle genomes, or without tags), as counts by allele (v6, v5, other):
 *     #Z <tab> target id <tab> 3 counts for reads with 2 or more other tags <tab> 3 counts for reads with fewer
 * Usage: hifiscan targets.scan tags.scan < reads > observations      (statistics on stderr)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define K 31
#define MAXPRINT 2000
typedef struct { int type, id, next; } ent_t;            /* type: 0 L, 1 R, 2 rc(R), 3 rc(L), 4 tag, 5 rc(tag) */
typedef struct { char *id; int chrom; long g; char *m6, *m5; int l6, l5, maxmid; } tgt_t;
typedef struct { int chrom; long pos; } tag_t;
typedef struct { int tag; long pos; int rc; } hit_t;
typedef struct { int t; int rc; long a, b; } obs_t;
static ent_t *ents; static int nent = 0, capent = 0;
static uint64_t *hkeys; static int *hvals; static uint64_t hsize, hmask;
static tgt_t *tg; static int ntg = 0, captg = 0;
static tag_t *tags; static int ntag = 0, captag = 0;
static inline int code(char c){ switch(c){case 'A':case 'a':return 0;case 'C':case 'c':return 1;case 'G':case 'g':return 2;case 'T':case 't':return 3;default:return -1;} }
static inline uint64_t mix(uint64_t x){ x ^= x >> 33; x *= 0xff51afd7ed558ccdULL; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL; x ^= x >> 33; return x; }
static void revcomp(const char *s, long len, char *o){ for(long i=0;i<len;i++){ char c=s[len-1-i]; o[i]= c=='A'?'T': c=='C'?'G': c=='G'?'C': c=='T'?'A':'N'; } o[len]=0; }
static int key_of(const char *s, uint64_t *k){ uint64_t v=0; for(int i=0;i<K;i++){ int c=code(s[i]); if(c<0) return 0; v=(v<<2)|(uint64_t)c; } *k=v; return 1; }
static void add_ent(const char *s, int type, int id){
  uint64_t k; if(!key_of(s,&k)) return;
  if (nent == capent){ capent = capent ? capent*2 : 1<<16; ents = realloc(ents, capent*sizeof(ent_t)); }
  uint64_t h = mix(k) & hmask;
  while (hvals[h] != -1 && hkeys[h] != k) h = (h+1) & hmask;
  ents[nent].type = type; ents[nent].id = id; ents[nent].next = hvals[h];
  hkeys[h] = k; hvals[h] = nent++;
}
static char *dupseq(const char *s){ return strcmp(s,"-") ? strdup(s) : strdup(""); }
int main(int argc, char **argv){
  if (argc < 3){ fprintf(stderr,"usage: hifiscan targets.scan tags.scan < reads\n"); return 1; }
  char *line = NULL; size_t cap = 0; ssize_t len;
  /* ---- pass 1: count, to size the hash */
  FILE *f = fopen(argv[1],"r"); if(!f){perror("targets");return 1;}
  char **La = NULL, **Ra = NULL;
  static char id[256]; char *L = malloc(1<<20), *R = malloc(1<<20), *m6 = malloc(1<<20), *m5 = malloc(1<<20);
  int chrom, maxmid; long g;
  while (fscanf(f, "%255s %d %ld %1048575s %1048575s %1048575s %1048575s %d", id, &chrom, &g, L, R, m6, m5, &maxmid) == 8){
    if (ntg == captg){ captg = captg ? captg*2 : 1<<16; tg = realloc(tg, captg*sizeof(tgt_t)); La = realloc(La, captg*sizeof(char*)); Ra = realloc(Ra, captg*sizeof(char*)); }
    tg[ntg].id = strdup(id); tg[ntg].chrom = chrom; tg[ntg].g = g; tg[ntg].m6 = dupseq(m6); tg[ntg].m5 = dupseq(m5);
    tg[ntg].l6 = strlen(tg[ntg].m6); tg[ntg].l5 = strlen(tg[ntg].m5); tg[ntg].maxmid = maxmid;
    if ((int)strlen(L) != K || (int)strlen(R) != K){ fprintf(stderr,"anchor of %s is not %d bp\n", id, K); return 1; }
    La[ntg] = strdup(L); Ra[ntg] = strdup(R); ntg++;
  }
  fclose(f);
  f = fopen(argv[2],"r"); if(!f){perror("tags");return 1;}
  char **Ts = NULL; long pos;
  while (fscanf(f, "%d %ld %1048575s", &chrom, &pos, L) == 3){
    if (ntag == captag){ captag = captag ? captag*2 : 1<<20; tags = realloc(tags, captag*sizeof(tag_t)); Ts = realloc(Ts, captag*sizeof(char*)); }
    tags[ntag].chrom = chrom; tags[ntag].pos = pos; Ts[ntag] = strdup(L); ntag++;
  }
  fclose(f);
  hsize = 1; while (hsize < ((uint64_t)ntg*4 + (uint64_t)ntag*2) * 3) hsize <<= 1; hmask = hsize-1;
  hkeys = malloc(hsize*sizeof(uint64_t)); hvals = malloc(hsize*sizeof(int));
  for (uint64_t i=0;i<hsize;i++) hvals[i] = -1;
  char rc[K+1];
  for (int t=0;t<ntg;t++){
    add_ent(La[t],0,t); add_ent(Ra[t],1,t);
    revcomp(Ra[t],K,rc); add_ent(rc,2,t); revcomp(La[t],K,rc); add_ent(rc,3,t);
  }
  for (int t=0;t<ntag;t++){ add_ent(Ts[t],4,t); revcomp(Ts[t],K,rc); add_ent(rc,5,t); free(Ts[t]); }
  free(Ts);
  fprintf(stderr,"targets %d, tags %d, index entries %d, hash size %lu\n", ntg, ntag, nent, (unsigned long)hsize);
  int nchrom = 0; for (int t=0;t<ntag;t++) if (tags[t].chrom >= nchrom) nchrom = tags[t].chrom + 1;
  for (int t=0;t<ntg;t++) if (tg[t].chrom >= nchrom) nchrom = tg[t].chrom + 1;
  long *cstart = calloc(nchrom+1, sizeof(long)), *cend = calloc(nchrom+1, sizeof(long));
  for (int t=0;t<ntag;t++){
    if (t && (tags[t].chrom < tags[t-1].chrom || (tags[t].chrom == tags[t-1].chrom && tags[t].pos < tags[t-1].pos))){ fprintf(stderr,"tags are not sorted\n"); return 1; }
    if (t == 0 || tags[t].chrom != tags[t-1].chrom) cstart[tags[t].chrom] = t;
    cend[tags[t].chrom] = t + 1;
  }
  long (*zc)[6] = calloc(ntg, sizeof(long[6]));
  long *lastL = malloc(ntg*sizeof(long)), *lastQ = malloc(ntg*sizeof(long));
  long *readL = malloc(ntg*sizeof(long)), *readQ = malloc(ntg*sizeof(long));
  for (int t=0;t<ntg;t++){ readL[t] = readQ[t] = -1; }
  hit_t *hits = NULL; long nhit = 0, caphit = 0;
  obs_t *obs = NULL; long nobs = 0, capobs = 0;
  char *buf = malloc(MAXPRINT+2);
  long nreads = 0, nbases = 0, nout = 0, nzero = 0;
  const uint64_t kmask = ((1ULL<<(2*K))-1);
  while ((len = getline(&line,&cap,stdin)) > 0){
    while (len>0 && (line[len-1]=='\n'||line[len-1]=='\r')) len--;
    const char *s = line; long n = len;
    nhit = 0; nobs = 0;
    uint64_t k = 0; int valid = 0;
    for (long i=0;i<n;i++){
      int c = code(s[i]);
      if (c < 0){ valid = 0; k = 0; continue; }
      k = ((k<<2)|(uint64_t)c) & kmask; if (++valid < K) continue;
      uint64_t h = mix(k) & hmask;
      while (hvals[h] != -1 && hkeys[h] != k) h = (h+1) & hmask;
      if (hvals[h] == -1) continue;
      long st = i-K+1;
      for (int e = hvals[h]; e != -1; e = ents[e].next){
        int t = ents[e].id;
        switch (ents[e].type){
          case 0: lastL[t] = st; readL[t] = nreads; break;
          case 2: lastQ[t] = st; readQ[t] = nreads; break;
          case 1: case 3: {
            int isrc = ents[e].type == 3;
            long *last = isrc ? lastQ : lastL, *rd = isrc ? readQ : readL;
            if (rd[t] != nreads) break;
            long a = last[t] + K, d = st - a;
            if (d < 0 || d > tg[t].maxmid) break;
            if (nobs == capobs){ capobs = capobs ? capobs*2 : 1024; obs = realloc(obs, capobs*sizeof(obs_t)); }
            obs[nobs].t = t; obs[nobs].rc = isrc; obs[nobs].a = a; obs[nobs].b = st; nobs++;
            break; }
          default:
            if (nhit == caphit){ caphit = caphit ? caphit*2 : 4096; hits = realloc(hits, caphit*sizeof(hit_t)); }
            hits[nhit].tag = t; hits[nhit].pos = st; hits[nhit].rc = ents[e].type == 5; nhit++;
        }
      }
    }
    for (long o=0;o<nobs;o++){
      tgt_t *T = &tg[obs[o].t]; long a = obs[o].a, b = obs[o].b; int isrc = obs[o].rc;
      long gs = T->g, ge = T->g + T->l6; int ok = 0, bad = 0;
      for (long j=0;j<nhit;j++){
        tag_t *G = &tags[hits[j].tag]; long r = hits[j].pos, expect, dist;
        if (r + K > a && r < b) continue;                       /* overlaps the variable stretch: not informative */
        if (!isrc){ if (r < a){ expect = gs - (a - r); dist = a - r; } else { expect = ge + (r - b); dist = r - b; } }
        else      { if (r < a){ expect = ge + (a - K - r); dist = a - r; } else { expect = gs + b - K - r; dist = r - b; } }
        long tol = 40 + dist/50, df = G->pos - expect; if (df < 0) df = -df;
        if (G->chrom == T->chrom && hits[j].rc == isrc && df <= tol) ok++; else bad++;
      }
      long m = b - a; const char *al; int cls = 2;
      if (m > MAXPRINT){ snprintf(buf, MAXPRINT, "*%ld", m); al = buf; }
      else {
        if (!isrc){ memcpy(buf, s+a, m); buf[m] = 0; } else revcomp(s+a, m, buf);
        if (m == T->l6 && !memcmp(buf, T->m6, m)){ al = "6"; cls = 0; }
        else if (m == T->l5 && !memcmp(buf, T->m5, m)){ al = "5"; cls = 1; }
        else if (m == 0) al = ".";
        else al = buf;
      }
      if (ok == 0){ zc[obs[o].t][(bad >= 2 ? 0 : 3) + cls]++; nzero++; continue; }
      /* tags that a read of this locus must contain: tags of v6 inside the stretch that the read would cover */
      long lo = !isrc ? gs - a : gs - (n - b), hi = !isrc ? ge + (n - b) : ge + a; int nexp = 0;
      { long x0 = cstart[T->chrom], x1 = cend[T->chrom], l = x0, r = x1;
        while (l < r){ long mid = (l + r) / 2; if (tags[mid].pos < lo) l = mid + 1; else r = mid; }
        for (long x = l; x < x1 && tags[x].pos + K <= hi; x++) if (!(tags[x].pos + K > gs && tags[x].pos < ge)) nexp++; }
      printf("%s\t%c\t%d\t%d\t%d\t%s\n", T->id, isrc ? '-' : '+', ok, bad, nexp, al); nout++;
    }
    nreads++; nbases += n;
  }
  for (int t=0;t<ntg;t++){
    long *z = zc[t];
    if (z[0]+z[1]+z[2]+z[3]+z[4]+z[5]) printf("#Z\t%s\t%ld\t%ld\t%ld\t%ld\t%ld\t%ld\n", tg[t].id, z[0], z[1], z[2], z[3], z[4], z[5]);
  }
  fprintf(stderr,"HIFISCAN reads %ld bases %ld observations %ld without_consistent_tag %ld\n", nreads, nbases, nout, nzero);
  return 0;
}
