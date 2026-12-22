/* qfind --- A spaceship search program by Matthias Merzenich.
** 
** This is an attempt at combining the functionality of gfind and zfind.
**
** Based on code by David Eppstein, zdr, Paul Tooke, and Tomas Rokicki.
** Thanks also to Frank Everdij, Adam P. Goucher, Alex Greason, and
** praosylen for additional code and suggestions.
*/

/*  qfind allows the spaceship velocity to be set at run time.  However,     */
/*  the option is available to compile qfind with a predetermined velocity.  */
/*  This may result in the search running slightly faster.  To compile with  */
/*  a predetermined velocity, uncomment the two lines below and change the   */
/*  values as desired.  For searches with a predetermined velocity you must  */
/*  have gcd(PERIOD,OFFSET) = 1.                                             */

//#define PERIOD 5
//#define OFFSET 2

/*  Lookahead caching seems to speed up searches for spaceships with         */
/*  velocities exceeding 2c/5 and slow down searches for spaceships with     */
/*  velocities at or below 2c/5.  If you compile qfind with a predetermined  */
/*  velocity, lookahead caching will automatically be enabled or disabled    */
/*  depending on your choice of PERIOD and OFFSET.  To override the          */
/*  automatic choice, uncomment one of the following two lines.              */

//#define NOCACHE
//#define FORCECACHE

#if defined(_MSC_VER)
   #define ALWAYS_INLINE __forceinline
#elif defined(__GNUC__) || defined(__clang__)
   #define ALWAYS_INLINE inline __attribute__((always_inline))
#else
   #define ALWAYS_INLINE inline
#endif

#if !defined(PERIOD) && !defined(OFFSET)
   #define PERIOD period
   #define OFFSET offset
   #define FWDOFF(x) fwdOff[x]
   #define BACKOFF(x) backOff[x]
   #define DOUBLEOFF(x) doubleOff[x]
   #define TRIPLEOFF(x) tripleOff[x]
#elif defined(PERIOD) && !defined(OFFSET)
   #error "OFFSET must be defined."
   #define OFFSET period   /* prevents irrelevant compiler errors */
#elif !defined(PERIOD) && defined(OFFSET)
   #error "PERIOD must be defined."
   #define PERIOD period   /* prevents irrelevant compiler errors */
#else
   #define QSIMPLE

   #define FWDOFF(x) (OFFSET)
   #define BACKOFF(x) (OFFSET)
   #define DOUBLEOFF(x) (2*OFFSET)
   #define TRIPLEOFF(x) (3*OFFSET)

   /* If QSIMPLE is defined, the last argument of lookAhead() is unused.  */
   /* The following line prevents an "unused parameter" compiler warning. */
   #define lookAhead(x,y,z) lookAhead(x,y)
   
   #if PERIOD < 1 || OFFSET < 1
      #error "Invalid value for PERIOD or OFFSET."
   #endif
   
   #if OFFSET > PERIOD && PERIOD > 0
      #error "OFFSET cannot exceed PERIOD."
   #endif
   
   #if OFFSET == PERIOD && PERIOD > 0
      #error "Photons are not supported."
   #endif
   
   #if 2 * OFFSET > PERIOD && PERIOD > 0
      #warning "Searches for speeds exceeding c/2 may not work correctly."
   #endif
   
   #if defined (NOCACHE)
      #if 5 * OFFSET > 2 * PERIOD && PERIOD > 0
         #warning "Searches for speeds exceeding 2c/5 may be slower without caching. It is recommended that you recompile with NOCACHE undefined."
      #endif
   #elif defined (FORCECACHE)
      #if 5 * OFFSET <= 2 * PERIOD && OFFSET > 0
         #warning "Searches for speeds at or below 2c/5 may be slower with caching. It is recommended that you recompile with NOCACHE defined."
      #endif
   #endif
   
   #ifndef FORCECACHE
      #if 5 * OFFSET <= 2 * PERIOD
         #define NOCACHE
      #endif
   #endif
#endif

/* FWDOFF is undefined only if there is already an error in compilation. */
/* The following macro definitions suppress unwanted compiler warnings.  */
#ifndef FWDOFF
   #define FWDOFF(x) pPhase   /* Prevents unused parameter warning */
   #define BACKOFF(x) 0
   #define DOUBLEOFF(x) 0
   #define TRIPLEOFF(x) 0
#endif

#include "common.h"

#ifdef QSIMPLE
   #define PPHASE_ARG 0
#else
   #define PPHASE_ARG pPhase
#endif

#ifdef QSIMPLE
   #if PERIOD > MAXPERIOD
      #error "maximum allowed PERIOD exceeded."
   #endif
#endif

#ifndef QSIMPLE
int fwdOff[MAXPERIOD], backOff[MAXPERIOD], doubleOff[MAXPERIOD], tripleOff[MAXPERIOD];

static inline int floorDiv(int a, int b) {
   int q = a / b;
   int r = a % b;
   if (r != 0 && ((r < 0) != (b < 0))) q--;
   return q;
}

static inline int posMod(int a, int b) {
   int r = a % b;
   if (r < 0) r += (b < 0 ? -b : b);
   return r;
}

void makePhases(void){
   int i;
   for (i = 0; i < period; i++) backOff[i] = -1;
   i = 0;
   for (;;) {
      int j = offset;
      while (backOff[(i+j)%period] >= 0 && j < period) j++;
      if (j == period) {
         backOff[i] = period-i;
         break;
      }
      backOff[i] = j;
      i = (i+j)%period;
   }
   for (i = 0; i < period; i++)
      fwdOff[(i+backOff[i])%period] = backOff[i];
   for (i = 0; i < period; i++) {
      int j = (i - fwdOff[i]);
      if (j < 0) j += period;
      doubleOff[i] = fwdOff[i] + fwdOff[j];
   }
   for (i = 0; i <  period; i++){
      int j = (i - fwdOff[i]);
      if (j < 0) j += period;
      tripleOff[i] = fwdOff[i] + doubleOff[j];
   }

   if (hashPhase) {
      int t0[MAXPERIOD], y0[MAXPERIOD], qAtT[MAXPERIOD];
      int ymax[MAXPERIOD][MAXPERIOD];
      int canonGenShift[MAXPERIOD], canonYShift[MAXPERIOD];

      /* Spacetime coordinates */
      /* Here the phase q corresponds to the BFS depth modulo the period,  */
      /* rather than the standard sequential order of generations of a     */
      /* periodic pattern.                                                 */
      /* Starting at BFS depth = 0 (phase q = 0, generation 0, row y = 0), */
      /* follow row y = 0 forward through generations gen = 0..period-1    */
      /* using backOff[q] to advance depth.  For the row at BFS depth      */
      /* q (0 <= q < period), y0[q] = -(depth / period) is its vertical    */
      /* row coordinate relative to y = 0, and t0[q] is its generation.    */
      /* qAtT[gen] maps generation to phase.                               */
      int q = 0;
      int depth = 0;
      for (int gen = 0; gen < period; gen++) {
         t0[q] = gen;
         y0[q] = -(depth / period);
         qAtT[gen] = q;
         depth += backOff[q];
         q = (q + backOff[q]) % period;
      }

      /* Frontier profile */
      /* Suppose the BFS has just placed a row at BFS depth p (0 <= p < period). */
      /* Any generation whose phase q in [0..period-1] satisfies q <= p already  */
      /* has its row at y0[q] filled; any generation with q > p has not reached  */
      /* y0[q] yet, so its newest filled row is one cycle earlier at y0[q] - 1.  */
      /* ymax[p][gen] records this frontier row coordinate for each generation.  */
      for (int p = 0; p < period; p++) {
         for (int gen = 0; gen < period; gen++) {
            int q = qAtT[gen];
            ymax[p][gen] = y0[q] - (q > p ? 1 : 0);
         }
      }

      /* Phase equivalence classes */
      /* Group phases whose frontier profiles ymax[p][] are identical up to a */
      /* shift in generation (genShift) and vertical row (yShift), accounting */
      /* for the spaceship's row shift by -offset every period.  Each phase p */
      /* maps to the smallest matching phase c <= p (defaulting to p if there */
      /* is no earlier match).                                                */
      for (int p = 0; p < period; p++) {
         canonPhase[p] = p;
         canonGenShift[p] = 0;
         canonYShift[p] = 0;
         int found = 0;
         for (int c = 0; c < p && !found; c++) {
            for (int genShift = 0; genShift < period; genShift++) {
               int yShift = ymax[p][genShift] - ymax[c][0];
               int match = 1;
               for (int gen = 0; gen < period; gen++) {
                  int shiftedGen = gen + genShift;
                  int shiftedY = ymax[p][shiftedGen % period]
                                 - offset * (shiftedGen / period);
                  if (shiftedY != ymax[c][gen] + yShift) {
                     match = 0;
                     break;
                  }
               }
               if (match) {
                  canonPhase[p] = c;
                  canonGenShift[p] = genShift;
                  canonYShift[p] = yShift;
                  found = 1;
                  break;
               }
            }
         }
      }

      /* Canonical permutation */
      /* For each phase p and each canonical history slot canonIdx (0..2*period-1) */
      /* of its representative c = canonPhase[p], find the matching history index  */
      /* rowIdx behind p by mapping canonIdx -> (y, gen) in c's frame, shifting    */
      /* into p's frame, wrapping gen into [0..period-1], and mapping back to p.   */
      /* Recall that a node's state in the search tree is a sequence of 2*period   */
      /* rows.  For a phase-p node, perm[p][i] is how many steps back to find the  */
      /* row that corresponds to the row i steps back in the canonical phase       */
      /* c = canonPhase[p] of p's equivalence class.  We can then compare two      */
      /* nodes a (at phase p) and b (at phase q) in the same equivalence class by  */
      /* comparing the row perm[p][i] steps back from a with the row perm[q][i]    */
      /* steps back from b for all i in [0..2*period-1].                           */
      for (int p = 0; p < period; p++) {
         int c = canonPhase[p];
         int seen[2 * MAXPERIOD] = {0};
         for (int canonIdx = 0; canonIdx < 2 * period; canonIdx++) {
            /* 1. Spacetime coordinate of slot canonIdx behind canonical phase c */
            int canonDepth = c - canonIdx;
            int canonQ = posMod(canonDepth, period);
            int canonCycle = floorDiv(canonDepth, period);
            int canonY = y0[canonQ] + canonCycle;
            int canonGen = t0[canonQ];

            /* 2. Shift into phase p's coordinate frame */
            int targetY = canonY + canonYShift[p];
            int targetGen = canonGen + canonGenShift[p];

            /* 3. Wrap generation into [0..period-1] via (y, gen + period) == (y + offset, gen) */
            int genWrap = floorDiv(targetGen, period);
            int wrappedGen = posMod(targetGen, period);
            int wrappedY = targetY + offset * genWrap;

            /* 4. Convert (wrappedY, wrappedGen) back to a history offset behind p */
            int targetQ = qAtT[wrappedGen];
            int targetDepth = (wrappedY - y0[targetQ]) * period + targetQ;
            int rowIdx = p - targetDepth;

            /* defensive error check in case any future modifications above break things */
            if (rowIdx < 0 || rowIdx >= 2 * period || seen[rowIdx]) {
               fprintf(stderr, "Internal error: invalid perm[%d][%d]=%d (period=%d, offset=%d)\n",
                       p, canonIdx, rowIdx, period, offset);
               abort();
            }
            seen[rowIdx] = 1;
            perm[p][canonIdx] = rowIdx;
         }
      }
   }
}
#endif

#if defined(__GNUC__) || defined(__clang__)
   #define LIKELY(x)   __builtin_expect(!!(x), 1)
   #define UNLIKELY(x) __builtin_expect(!!(x), 0)
#else
   #define LIKELY(x)   (x)
   #define UNLIKELY(x) (x)
#endif

/* Pull out the inner lookahead loops so we can check params[P_TABLEMODE]   */
/* once outside the loop.  getoffset2() can call makeRow(), so the compiler */
/* won't hoist the check on its own.  Passing tableMode as a constant lets  */
/* the optimizer specialize each version without duplicating the loop code. */
static inline int hasNonEmptyBucket(const uint16_t *subtable, int targetRow, int tableMode) {
   switch (tableMode) {
      case TABLE_COMPACT:
         return BITSET(subtable, targetRow);
      case TABLE_BASIC:
         return subtable[targetRow + 1] != subtable[targetRow];
      default:
         return 0;
   }
}

/* Per-thread scratch buffers for lookAheadBasic() when using TABLE_FACTORED.
** Factored mode has no pre-built full-row lists, so factoredRows() joins the
** low and high half-tables into these buffers.  Non-factored modes return
** direct pointers into gInd3 and ignore the buffer, so this returns NULL. */
static _Thread_local uint16_t *basicDecodeBuf[5];

static inline uint16_t *getBasicDecodeBuf(int slot) {
   if (params[P_TABLEMODE] != TABLE_FACTORED)
      return NULL;
   if (UNLIKELY(!basicDecodeBuf[slot])) {
      basicDecodeBuf[slot] = (uint16_t*)malloc(DECODE_CAP * sizeof(uint16_t));
      if (!basicDecodeBuf[slot]) {
         fprintf(stderr, "Error: out of memory allocating decode buffer\n");
         exit(1);
      }
   }
   return basicDecodeBuf[slot];
}

static inline int lookAheadBasicInner(const uint16_t *riStart23, int numRows23,
                                         const uint16_t *riStart22, int numRows22,
                                         int row13, int tableMode) {
   for (int ri23 = 0; ri23 < numRows23; ++ri23) {
      int row23 = riStart23[ri23];
      if (tableMode == TABLE_FACTORED) {
         uint32_t loBase;
         uint32_t hiBase;
         factoredBases(row13, row23, &loBase, &hiBase);
         for (int ri22 = 0; ri22 < numRows22; ++ri22) {
            if (factoredHasRowBase(loBase, hiBase, riStart22[ri22]))
               return 1;
         }
      }
      else {
         const uint16_t *p = getoffset2(row13, row23);
         for (int ri22 = 0; ri22 < numRows22; ++ri22) {
            int row22 = riStart22[ri22];
            if (hasNonEmptyBucket(p, row22, tableMode))
               return 1;
         }
      }
   }
   return 0;
}

static int lookAheadBasic(row *pRows, int a, int pPhase){
   (void)pPhase;
   /* indices: first digit represents vertical offset,      */
   /*          second digit represents generational offset  */
   int ri11, ri12, ri13;
   const uint16_t *riStart11, *riStart12, *riStart13, *riStart22, *riStart23;
   int numRows11, numRows12, numRows13, numRows22, numRows23;
   int row11, row12, row13;
   uint64_t id11;
   uint64_t id12;
   uint64_t id13 = 0;
   (void)id11;
   (void)id12;
   (void)id13;
#ifndef NOCACHE
   int k;
#endif
   
   
   getoffsetcountWithId(pRows[a - PERIOD - FWDOFF(pPhase)],
                        pRows[a - FWDOFF(pPhase)],
                        pRows[a], &riStart11, &numRows11,
                        getBasicDecodeBuf(0), &id11);
   if (!numRows11)
      return 0;
   
   getoffsetcountWithId(pRows[a - PERIOD - DOUBLEOFF(pPhase)],
                        pRows[a - DOUBLEOFF(pPhase)],
                        pRows[a - FWDOFF(pPhase)], &riStart12, &numRows12,
                        getBasicDecodeBuf(1), &id12);
   if (!numRows12)
      return 0;
   
#if !defined(QSIMPLE)   /* No need for conditional when using QSIMPLE */
   if (TRIPLEOFF(pPhase) >= PERIOD)
#endif
   
#if !defined(QSIMPLE) || 3*OFFSET >= PERIOD
   {
      riStart13 = pRows + (a + PERIOD - TRIPLEOFF(pPhase));
      numRows13 = 1;
   #ifndef NOCACHE
      id13 = (uint64_t)(uintptr_t)(gcount + riStart13[0]);
      k = getCacheKey(id11, id12, id13,
         (pRows[a-DOUBLEOFF(pPhase)] << width) + pRows[a-TRIPLEOFF(pPhase)]);
   #endif
   }
#endif
   
#if !defined(QSIMPLE)   /* No need for conditional when using QSIMPLE */
   else
#endif
   
#if !defined(QSIMPLE) || 3*OFFSET < PERIOD
   {
      getoffsetcountWithId(pRows[a - PERIOD - TRIPLEOFF(pPhase)],
                           pRows[a - TRIPLEOFF(pPhase)],
                           pRows[a - DOUBLEOFF(pPhase)], &riStart13, &numRows13, getBasicDecodeBuf(2), &id13);
      if (!numRows13)
         return 0;
   #ifndef NOCACHE
      k = getCacheKey(id11, id12, id13,
         (pRows[a-DOUBLEOFF(pPhase)] << width) + pRows[a-TRIPLEOFF(pPhase)]);
   #endif
   }
#endif
   
#ifndef NOCACHE
   if (k < 0)
      return k+2;
#endif
   
   for (ri11 = 0; ri11 < numRows11; ++ri11){
      row11 = riStart11[ri11];
      for (ri12 = 0; ri12 < numRows12; ++ri12){
         row12 = riStart12[ri12];
         getoffsetcount(pRows[a - DOUBLEOFF(pPhase)],
                        row12, row11, &riStart22, &numRows22,
                        getBasicDecodeBuf(3));
         if (!numRows22) continue;
         
         for (ri13 = 0; ri13 < numRows13; ++ri13){
            row13 = riStart13[ri13];
            getoffsetcount(pRows[a - TRIPLEOFF(pPhase)],
                           row13, row12, &riStart23, &numRows23,
                           getBasicDecodeBuf(4));
            if (!numRows23) continue;
            
            int found;
            if (params[P_TABLEMODE] == TABLE_FACTORED)
               found = lookAheadBasicInner(riStart23, numRows23, riStart22, numRows22, row13, TABLE_FACTORED);
            else if (params[P_TABLEMODE] == TABLE_COMPACT)
               found = lookAheadBasicInner(riStart23, numRows23, riStart22, numRows22, row13, TABLE_COMPACT);
            else
               found = lookAheadBasicInner(riStart23, numRows23, riStart22, numRows22, row13, TABLE_BASIC);
            if (found) {
#ifndef NOCACHE
               setCacheKey(k, 1);
#endif
               return 1;
            }
         }
      }
   }
#ifndef NOCACHE
   setCacheKey(k, 0);
#endif
   return 0;
}

/* Let f = FWDOFF(pPhase), d = DOUBLEOFF(pPhase), and t = TRIPLEOFF(pPhase). */
/* Looking back 1, 2, and 3 generations from candidate row pRows[a]:         */
/*                                                                           */
/*  Gen (g - 3)                 Gen (g - 2)                 Gen (g - 1)                 Gen g    */
/*  -----------                 -----------                 -----------                 -----    */
/*  pRows[a - PERIOD - t] (c1)  pRows[a - PERIOD - d] (b1)  pRows[a - PERIOD - f] (a1)           */
/*  pRows[a - t] (c2)     ----> pRows[a - d] (b2)     ----> pRows[a - f] (a2)     ----> pRows[a] */
/*  row13 (in rows13)           row12 (in rows12)           row11 (in S11)                       */
/*  row23 (in S23)              row22 (in S22)                                                   */
/*                                                                            */
/* Note: when t >= PERIOD, row13 is already known at pRows[a + PERIOD - t];   */
/* Stage 0 saves it in singleRow13 and sets isSingleRow13 = 1 (c1 is unused). */
typedef struct {
   TableRef subtable11;        /* subtable(a1, a2) pointer or factored ref */
   const uint16_t *rows12;     /* S12: direct pointer or decoded into decode12 */
   const uint16_t *rows13;     /* S13: direct pointer, &singleRow13, or decode13 */
   TableRef *subtables22;      /* cached subtable(b2, row12) per row12 in rows12 (0 = unset) */
   TableRef *subtables23;      /* cached subtable(c2, row13) per row13 in rows13 (0 = unset) */
   uint16_t *decode12;         /* decode buffer for rows12 (TABLE_FACTORED only) */
   uint16_t *decode13;         /* decode buffer for rows13 (TABLE_FACTORED only) */
   int numRows12, numRows13;
   int capacity12, capacity13; /* allocated lengths of subtables22 and subtables23 */
   row a2, b1, b2, c1, c2;     /* parent rows used for Stage 1 / inner-loop lookups */
   row singleRow13;            /* backing value for rows13 when isSingleRow13 is true */
   _Bool isSingleRow13;        /* true when t >= PERIOD (row13 is known without lookup) */
   _Bool isStage0Built;        /* stage 0: subtable11 and parent rows are populated */
   _Bool isStage1Built;        /* stage 1: rows12, rows13, and subtable caches are ready */
} LAContext;

/* Each thread keeps a flat array of LAContext structs aligned 1-to-1 with  */
/* pRows[a].  Contexts are allocated on demand and reused across calls;     */
/* invalidating a context only clears its built flags so its inner subtable */
/* pointer arrays (subtables22, subtables23) can be reused without realloc. */
static _Thread_local LAContext *laContextList = NULL;
static _Thread_local int laContextCapacity = 0;

static void growLAContextList(int requiredIndex) {
   int newCapacity = laContextCapacity ? laContextCapacity : 64;
   while (newCapacity <= requiredIndex)
      newCapacity *= 2;
   LAContext *newList = (LAContext *)realloc(
      laContextList, (size_t)newCapacity * sizeof(*newList));
   if (!newList) {
      fprintf(stderr, "Error: out of memory allocating lookahead contexts\n");
      exit(1);
   }
   memset(newList + laContextCapacity, 0,
          (size_t)(newCapacity - laContextCapacity) * sizeof(*newList));
   laContextList = newList;
   laContextCapacity = newCapacity;
}

static inline LAContext *getLAContext(int rowIndex) {
   if (UNLIKELY(rowIndex >= laContextCapacity))
      growLAContextList(rowIndex);
   return &laContextList[rowIndex];
}

static void invalidateSplitLAContext(int rowIndex);
static void invalidateAllSplitLAContexts(void);

/* Mark the cached context for one pRows index (or all indices) as stale. */
/* Inner arrays (subtables22, subtables23) stay allocated for reuse.      */
static inline void invalidateLAContext(int rowIndex) {
   LAContext *context = getLAContext(rowIndex);
   context->isStage0Built = 0;
   context->isStage1Built = 0;
   invalidateSplitLAContext(rowIndex);
}

static inline void invalidateAllLAContexts(void) {
   for (int i = 0; i < laContextCapacity; ++i) {
      laContextList[i].isStage0Built = 0;
      laContextList[i].isStage1Built = 0;
   }
   invalidateAllSplitLAContexts();
}

/* Stage 0: cache the candidate-independent parent rows and subtable11.  */
/* Called once per parent node on the first candidate tested at index a. */
static void initLAContextStage0(LAContext *context, const row *pRows, int a, int pPhase) {
   (void)pPhase;
   const row a1 = pRows[a - PERIOD - FWDOFF(pPhase)];

   context->a2 = pRows[a - FWDOFF(pPhase)];
   context->b1 = pRows[a - PERIOD - DOUBLEOFF(pPhase)];
   context->b2 = pRows[a - DOUBLEOFF(pPhase)];
   context->c2 = pRows[a - TRIPLEOFF(pPhase)];
   context->isSingleRow13 = (TRIPLEOFF(pPhase) >= PERIOD);
   if (context->isSingleRow13) {
      context->singleRow13 = pRows[a + PERIOD - TRIPLEOFF(pPhase)];
   }
   else {
      context->c1 = pRows[a - PERIOD - TRIPLEOFF(pPhase)];
   }
   if (params[P_TABLEMODE] == TABLE_FACTORED)
      context->subtable11 = (TableRef)factoredTableRef(a1, context->a2);
   else
      context->subtable11 = (TableRef)getoffset2(a1, context->a2);
   context->isStage0Built = 1;
}

/* Stage 1: populate rows12, rows13, and reset the lazy subtable22/23 caches. */
/* Deferred until some candidate at index a actually has a non-empty S11.     */
static void initLAContextStage1(LAContext *context) {

   if (params[P_TABLEMODE] == TABLE_FACTORED && !context->decode12) {
      context->decode12 = (uint16_t*)malloc(DECODE_CAP * sizeof(uint16_t));
      context->decode13 = (uint16_t*)malloc(DECODE_CAP * sizeof(uint16_t));
      if (!context->decode12 || !context->decode13) {
         fprintf(stderr, "Error: out of memory allocating lookahead decode buffers\n");
         exit(1);
      }
   }

   getoffsetcount(context->b1, context->b2, context->a2,
                  &context->rows12, &context->numRows12, context->decode12);
   if (!context->numRows12) {
      context->numRows13 = 0;
      context->isStage1Built = 1;
      return;
   }

   if (context->isSingleRow13) {
      context->rows13 = &context->singleRow13;
      context->numRows13 = 1;
   }
   else {
      getoffsetcount(context->c1, context->c2, context->b2,
                     &context->rows13, &context->numRows13, context->decode13);
      if (!context->numRows13) {
         context->isStage1Built = 1;
         return;
      }
   }

   if (context->numRows12 > context->capacity12) {
      context->capacity12 = 2 * context->numRows12;
      TableRef *newSubtables22 = (TableRef *)realloc(
         context->subtables22, (size_t)context->capacity12 * sizeof(*newSubtables22));
      if (!newSubtables22) {
         fprintf(stderr, "Error: out of memory allocating lookahead subtables22\n");
         exit(1);
      }
      context->subtables22 = newSubtables22;
   }
   if (context->numRows13 > context->capacity13) {
      context->capacity13 = 2 * context->numRows13;
      TableRef *newSubtables23 = (TableRef *)realloc(
         context->subtables23, (size_t)context->capacity13 * sizeof(*newSubtables23));
      if (!newSubtables23) {
         fprintf(stderr, "Error: out of memory allocating lookahead subtables23\n");
         exit(1);
      }
      context->subtables23 = newSubtables23;
   }

   memset(context->subtables22, 0, (size_t)context->numRows12 * sizeof(*context->subtables22));
   memset(context->subtables23, 0, (size_t)context->numRows13 * sizeof(*context->subtables23));
   context->isStage1Built = 1;
}

/* Per-thread scratch for collecting non-empty S22(row12, row11) slices     */
/* across row11 in rows11 before iterating over rows13 / rows23.              */
static _Thread_local const uint16_t **laSlices22 = NULL;
static _Thread_local int *laSliceLengths22 = NULL;
static _Thread_local int laSliceCapacity22 = 0;

static void growLASlices22(int requiredCount) {
   int newCapacity = 2 * requiredCount;
   const uint16_t **newSlices = (const uint16_t **)realloc(
      (void *)laSlices22, (size_t)newCapacity * sizeof(*newSlices));
   if (!newSlices) {
      fprintf(stderr, "Error: out of memory allocating lookahead slice pointers\n");
      exit(1);
   }
   laSlices22 = newSlices;

   int *newLengths = (int *)realloc(
      laSliceLengths22, (size_t)newCapacity * sizeof(*newLengths));
   if (!newLengths) {
      fprintf(stderr, "Error: out of memory allocating lookahead slice lengths\n");
      exit(1);
   }
   laSliceLengths22 = newLengths;
   laSliceCapacity22 = newCapacity;
}

static _Thread_local uint16_t *ctxDecode11;
static _Thread_local uint16_t *ctxDecode22;
static _Thread_local uint16_t *ctxDecode23;

static inline int lookAheadContextInner(row row13, const uint16_t *rows23, int numRows23,
                                        int numSlices22, int tableMode, int useHalf) {
   for (int index23 = 0; index23 < numRows23; ++index23) {
      if (useHalf) {
         uint32_t loBase;
         uint32_t hiBase;
         factoredBases(row13, rows23[index23], &loBase, &hiBase);
         for (int sliceIndex = 0; sliceIndex < numSlices22; ++sliceIndex) {
            const uint16_t *sliceRows = laSlices22[sliceIndex];
            const int sliceLength = laSliceLengths22[sliceIndex];
            for (int entryIndex = 0; entryIndex < sliceLength; ++entryIndex) {
               if (factoredHasRowBase(loBase, hiBase, sliceRows[entryIndex]))
                  return 1;
            }
         }
      }
      else {
         const uint16_t *subtable33 = getoffset2(row13, rows23[index23]);
         for (int sliceIndex = 0; sliceIndex < numSlices22; ++sliceIndex) {
            const uint16_t *sliceRows = laSlices22[sliceIndex];
            const int sliceLength = laSliceLengths22[sliceIndex];
            for (int entryIndex = 0; entryIndex < sliceLength; ++entryIndex) {
               if (hasNonEmptyBucket(subtable33, sliceRows[entryIndex], tableMode))
                  return 1;
            }
         }
      }
   }
   return 0;
}

/* Pull out the context lookahead body so tableMode and useHalf can be passed as
** compile-time constants from lookAheadWithContext().  Because getoffset2() can
** call makeRow(), the compiler won't hoist global mode checks out of the loops on
** its own; ALWAYS_INLINE specializes each combination without duplicating code. */
static ALWAYS_INLINE int lookAheadWithContextT(row *pRows, int a, int pPhase, 
                                               const int tableMode, const int useHalf) {
#ifndef QSIMPLE
   /* When TRIPLEOFF(pPhase) == PERIOD, row13 is pRows[a] (the candidate itself) */
   /* rather than a fixed ancestor row, so it cannot be cached across siblings. */
   if (TRIPLEOFF(pPhase) == PERIOD)
      return lookAheadBasic(pRows, a, pPhase);
#elif 3*OFFSET == PERIOD
   return lookAheadBasic(pRows, a, pPhase);
#endif

   LAContext *context = getLAContext(a);
   if (UNLIKELY(!context->isStage0Built))
      initLAContextStage0(context, pRows, a, pPhase);

   if (tableMode == TABLE_FACTORED && UNLIKELY(!ctxDecode11)) {
      ctxDecode11 = (uint16_t*)malloc(DECODE_CAP * sizeof(uint16_t));
      ctxDecode22 = (uint16_t*)malloc(DECODE_CAP * sizeof(uint16_t));
      ctxDecode23 = (uint16_t*)malloc(DECODE_CAP * sizeof(uint16_t));
      if (!ctxDecode11 || !ctxDecode22 || !ctxDecode23) {
         fprintf(stderr, "Error: out of memory allocating context decode buffers\n");
         exit(1);
      }
   }

   int numRows11;
   const uint16_t *rows11;
   if (tableMode == TABLE_FACTORED)
      rows11 = factoredRows((uint32_t)context->subtable11, pRows[a], &numRows11, ctxDecode11);
   else
      rows11 = getSubtableSlice((const uint16_t *)context->subtable11, pRows[a], &numRows11);
   if (!numRows11)
      return 0;

   if (!context->isStage1Built)
      initLAContextStage1(context);
   if (!context->numRows12 || !context->numRows13)
      return 0;

   if (UNLIKELY(numRows11 > laSliceCapacity22))
      growLASlices22(numRows11);

   for (int index12 = 0; index12 < context->numRows12; ++index12) {
      const row row12 = context->rows12[index12];
      TableRef subtable22 = context->subtables22[index12];
      if (!subtable22) {
         subtable22 = (tableMode == TABLE_FACTORED)
            ? (TableRef)factoredTableRef(context->b2, row12)
            : (TableRef)getoffset2(context->b2, row12);
         context->subtables22[index12] = subtable22;
      }

      /* Collect all non-empty S22(row12, row11) slices for row11 in rows11.
      ** In factored mode, slices of one table are disjoint (at most 2^width
      ** entries total), so they pack sequentially into ctxDecode22. */
      int numSlices22 = 0;
      long used = 0;
      for (int index11 = 0; index11 < numRows11; ++index11) {
         int sliceLength;
         const uint16_t *sliceRows;
         if (tableMode == TABLE_FACTORED) {
            sliceRows = factoredRows((uint32_t)subtable22, rows11[index11], &sliceLength, ctxDecode22 + used);
            used += sliceLength;
         } else {
            sliceRows = getSubtableSlice((const uint16_t *)subtable22, rows11[index11], &sliceLength);
         }
         if (!sliceLength)
            continue;
         laSlices22[numSlices22] = sliceRows;
         laSliceLengths22[numSlices22] = sliceLength;
         ++numSlices22;
      }
      if (!numSlices22)
         continue;

      for (int index13 = 0; index13 < context->numRows13; ++index13) {
         const row row13 = context->rows13[index13];
         TableRef subtable23 = context->subtables23[index13];
         if (!subtable23) {
            subtable23 = (tableMode == TABLE_FACTORED)
               ? (TableRef)factoredTableRef(context->c2, row13)
               : (TableRef)getoffset2(context->c2, row13);
            context->subtables23[index13] = subtable23;
         }

         int numRows23;
         const uint16_t *rows23;
         if (tableMode == TABLE_FACTORED)
            rows23 = factoredRows((uint32_t)subtable23, row12, &numRows23, ctxDecode23);
         else
            rows23 = getSubtableSlice((const uint16_t *)subtable23, row12, &numRows23);
         if (!numRows23)
            continue;

         if (lookAheadContextInner(row13, rows23, numRows23, numSlices22, tableMode, useHalf))
            return 1;
      }
   }
   return 0;
}

static int lookAheadWithContext(row *pRows, int a, int pPhase) {
   if (params[P_TABLEMODE] == TABLE_FACTORED)
      return lookAheadWithContextT(pRows, a, pPhase, TABLE_FACTORED, 1);
   if (params[P_TABLEMODE] == TABLE_COMPACT)
      return useFactoredInner
         ? lookAheadWithContextT(pRows, a, pPhase, TABLE_COMPACT, 1)
         : lookAheadWithContextT(pRows, a, pPhase, TABLE_COMPACT, 0);
   return useFactoredInner
      ? lookAheadWithContextT(pRows, a, pPhase, TABLE_BASIC, 1)
      : lookAheadWithContextT(pRows, a, pPhase, TABLE_BASIC, 0);
}

/* ========================================================================== *
** Split lookahead (--lookahead split)
**
** A full 3-generation cone (row11, row12, row13, row22, row23, row33) exists
** iff for some choice of the 2 overlap bits of all six rows, a low-half cone
** AND a high-half cone exist with those overlap bits.  For a given half of
** row11, the 1024-bit set of valid 10-bit overlap vectors for the other five
** rows depends only on half-rows and is memoized per thread in splitCache[].
** ========================================================================== */
#define OVERLAP_SET_WORDS 16   /* 1024 overlap vectors = 16 x 64 bits */

typedef struct {
   _Bool isBuilt;                       /* data below valid for the current parent */
   int lowA, highA;                     /* half-table pair index of (a1, a2)       */
   uint64_t contextLow, contextHigh;    /* half-row context keys (excluding row11) */
   int b2Low, c2Low, b2High, c2High;    /* halves of b2 and c2                     */
   uint8_t list12Low[256], list12High[256], list13Low[256], list13High[256];
   int len12Low, len12High, len13Low, len13High;
} SplitLAContext;

static _Thread_local SplitLAContext **splitLAContextList;
static _Thread_local int splitLAContextCapacity;

static inline SplitLAContext *getSplitLAContext(int rowIndex) {
   if (UNLIKELY(rowIndex >= splitLAContextCapacity)) {
      int newCapacity = splitLAContextCapacity ? splitLAContextCapacity : 64;
      while (newCapacity <= rowIndex) newCapacity *= 2;
      SplitLAContext **newList = (SplitLAContext**)realloc(
         splitLAContextList, (size_t)newCapacity * sizeof(*newList));
      if (!newList) {
         fprintf(stderr, "Error: out of memory allocating split lookahead contexts\n");
         exit(1);
      }
      splitLAContextList = newList;
      for (int i = splitLAContextCapacity; i < newCapacity; ++i) {
         splitLAContextList[i] = (SplitLAContext*)calloc(1, sizeof(SplitLAContext));
         if (!splitLAContextList[i]) {
            fprintf(stderr, "Error: out of memory allocating split lookahead context\n");
            exit(1);
         }
      }
      splitLAContextCapacity = newCapacity;
   }
   return splitLAContextList[rowIndex];
}

/* Copy all rows of one half-table bucket (every overlap group) into out[]. */
static inline int copyHalfBucket(const uint8_t *rowsBase, const uint16_t *offsets,
                                 int result, uint8_t *out) {
   const int start = offsets[result << 2];
   const int end = offsets[(result << 2) + 4];
   for (int i = start; i < end; i++) out[i - start] = rowsBase[i];
   return end - start;
}
#define LOW_BUCKET(pair, result, out) \
   copyHalfBucket(lowHalfRows + ((size_t)(pair) << LOW_HALF_BITS), \
                  lowHalfOffsets + (size_t)(pair) * LOW_OFFSETS_PER_PAIR, (result), (out))
#define HIGH_BUCKET(pair, result, out) \
   copyHalfBucket(highHalfRows + ((size_t)(pair) << HIGH_HALF_BITS), \
                  highHalfOffsets + (size_t)(pair) * HIGH_OFFSETS_PER_PAIR, (result), (out))

static void buildSplitLAContext(SplitLAContext *context, const row *pRows, int a, int pPhase) {
   (void)pPhase;
   const _Bool known13 = (TRIPLEOFF(pPhase) >= PERIOD);
   const int a1 = pRows[a - PERIOD - FWDOFF(pPhase)];
   const int a2 = pRows[a - FWDOFF(pPhase)];
   const int b1 = pRows[a - PERIOD - DOUBLEOFF(pPhase)];
   const int b2 = pRows[a - DOUBLEOFF(pPhase)];
   const int c2 = pRows[a - TRIPLEOFF(pPhase)];
   const int c1 = known13 ? pRows[a + PERIOD - TRIPLEOFF(pPhase)]
                          : pRows[a - PERIOD - TRIPLEOFF(pPhase)];
   const int lb = LOW_HALF_BITS;
   const int hb = HIGH_HALF_BITS;
   const int hs = HIGH_HALF_SHIFT;
   const int lr = LOW_RESULT_BITS;
   const int hr = HIGH_RESULT_BITS;
   const int lm = (1 << lb) - 1;
   const int rm = LOW_RESULT_MASK;
   context->lowA  = ((a1 & lm) << lb) | (a2 & lm);
   context->highA = ((a1 >> hs) << hb) | (a2 >> hs);
   context->b2Low = b2 & lm;
   context->c2Low = c2 & lm;
   context->b2High = b2 >> hs;
   context->c2High = c2 >> hs;
   /* The half cone depends only on these half-rows (plus row11's half): known13,
   ** b1, b2, a2's result bits, c1, c2.  At most 6*8 + 7 + 1 = 56 bits. */
   {
      uint64_t key = (uint64_t)known13;
      key = (key << lb) | (b1 & lm);  key = (key << lb) | (b2 & lm);  key = (key << lr) | (a2 & rm);
      key = (key << lb) | (c1 & lm);  key = (key << lb) | (c2 & lm);
      context->contextLow = key;
      key = (uint64_t)known13;
      key = (key << hb) | (b1 >> hs); key = (key << hb) | (b2 >> hs); key = (key << hr) | (a2 >> lr);
      key = (key << hb) | (c1 >> hs); key = (key << hb) | (c2 >> hs);
      context->contextHigh = key;
   }
   /* row12: evolve(b1, b2, row12) = a2 */
   context->len12Low  = LOW_BUCKET(((b1 & lm) << lb) | (b2 & lm), a2 & rm, context->list12Low);
   context->len12High = HIGH_BUCKET(((b1 >> hs) << hb) | (b2 >> hs), a2 >> lr, context->list12High);
   /* row13: evolve(c1, c2, row13) = b2, or the known row c1 */
   if (known13) {
      context->list13Low[0] = (uint8_t)(c1 & lm);
      context->len13Low = 1;
      context->list13High[0] = (uint8_t)(c1 >> hs);
      context->len13High = 1;
   } else {
      context->len13Low  = LOW_BUCKET(((c1 & lm) << lb) | (c2 & lm), b2 & rm, context->list13Low);
      context->len13High = HIGH_BUCKET(((c1 >> hs) << hb) | (c2 >> hs), b2 >> lr, context->list13High);
   }
   context->isBuilt = 1;
}

/* Overlap-vector set of the half cone for a fixed half of row11.  `isHigh`
** selects the half: low halves have their overlap in the top two bits
** (x >> HIGH_HALF_SHIFT) and result bits in the low LOW_RESULT_BITS bits; high
** halves have the overlap in the bottom two bits (x & 3) and result bits above
** it (x >> 1).
**
** Each of the 5 rows (row12, row13, row22, row23, row33) has a 2-bit overlap,
** forming a 10-bit index into the 1024-bit overlapSet[16] bitset:
**   word index (0..15)  = (overlap12 << 2) | overlap13
**   bit index  (0..63)  = (overlap22 << 4) | (overlap23 << 2) | overlap33
** Compiled once per half via ALWAYS_INLINE (isHigh is a compile-time constant). */
static ALWAYS_INLINE
void computeSplitHalfSetT(const SplitLAContext *context, int row11Half,
                          uint64_t *overlapSet, const int isHigh) {
   const int hs = HIGH_HALF_SHIFT;
   const int halfBits = isHigh ? HIGH_HALF_BITS : LOW_HALF_BITS;
   const int resultMask = LOW_RESULT_MASK;
   const int resultBits = isHigh ? HIGH_RESULT_BITS : LOW_RESULT_BITS;
   const uint8_t *masks = isHigh ? highHalfMasks : lowHalfMasks;
   const uint8_t *rowsAll = isHigh ? highHalfRows : lowHalfRows;
   const uint16_t *offsetsAll = isHigh ? highHalfOffsets : lowHalfOffsets;
   const size_t offsetsPerPair = isHigh ? HIGH_OFFSETS_PER_PAIR : LOW_OFFSETS_PER_PAIR;
   const uint8_t *list12 = isHigh ? context->list12High : context->list12Low;
   const uint8_t *list13 = isHigh ? context->list13High : context->list13Low;
   const int len12 = isHigh ? context->len12High : context->len12Low;
   const int len13 = isHigh ? context->len13High : context->len13Low;
   const int b2 = isHigh ? context->b2High : context->b2Low;
   const int c2 = isHigh ? context->c2High : context->c2Low;
   #define OVERLAP(x) (isHigh ? ((x) & 3) : ((x) >> hs))
   #define RESULT(x)  (isHigh ? ((x) >> 1) : ((x) & resultMask))
   /* All rows of half-table bucket (pair, result): rows[start .. end-1] */
   #define HALF_BUCKET(pair, result, rowsOut, lenOut) do { \
      const uint16_t *bucketOff = offsetsAll + (size_t)(pair) * offsetsPerPair + ((result) << 2); \
      rowsOut = rowsAll + ((size_t)(pair) << halfBits) + bucketOff[0]; \
      lenOut = bucketOff[4] - bucketOff[0]; \
   } while (0)
   uint8_t result22[256], shift22[256];
   for (int word = 0; word < OVERLAP_SET_WORDS; word++) overlapSet[word] = 0;
   const int res11 = RESULT(row11Half);
   for (int index12 = 0; index12 < len12; index12++) {
      const int row12Half = list12[index12];
      /* row22: evolve(b2, row12, row22) = row11 */
      const uint8_t *list22;
      int len22;
      HALF_BUCKET((b2 << halfBits) | row12Half, res11, list22, len22);
      if (!len22) continue;
      for (int i = 0; i < len22; i++) {
         result22[i] = (uint8_t)RESULT(list22[i]);
         shift22[i] = (uint8_t)(OVERLAP(list22[i]) << 4);
      }
      const int res12 = RESULT(row12Half);
      const int overlap12 = OVERLAP(row12Half) << 2;
      for (int index13 = 0; index13 < len13; index13++) {
         const int row13Half = list13[index13];
         /* row23: evolve(c2, row13, row23) = row12 */
         const uint8_t *list23;
         int len23;
         HALF_BUCKET((c2 << halfBits) | row13Half, res12, list23, len23);
         if (!len23) continue;
         uint64_t accum = 0;
         const uint8_t *maskRow = masks + ((size_t)(row13Half << halfBits) << resultBits);
         for (int index23 = 0; index23 < len23; index23++) {
            const int row23Half = list23[index23];
            /* row33: evolve(row13, row23, row33) = row22; the mask lists its overlaps */
            const uint8_t *mask33 = maskRow + ((size_t)row23Half << resultBits);
            const int shift23 = OVERLAP(row23Half) << 2;
            for (int index22 = 0; index22 < len22; index22++)
               accum |= (uint64_t)mask33[result22[index22]] << (shift22[index22] | shift23);
         }
         overlapSet[overlap12 | OVERLAP(row13Half)] |= accum;
      }
   }
   #undef OVERLAP
   #undef RESULT
   #undef HALF_BUCKET
}

static void computeSplitHalfSet(const SplitLAContext *context, int isHigh,
                                int row11Half, uint64_t *overlapSet) {
   if (isHigh) computeSplitHalfSetT(context, row11Half, overlapSet, 1);
   else        computeSplitHalfSetT(context, row11Half, overlapSet, 0);
}

/* Per-thread direct-mapped cache of half-cone sets, keyed by (context, row11 half). */
#define SPLIT_CACHE_BITS 16
typedef struct { uint64_t key; uint64_t overlapSet[OVERLAP_SET_WORDS]; } SplitCacheEntry;
static _Thread_local SplitCacheEntry *splitCache[2];

static inline const uint64_t *getSplitHalfSet(SplitLAContext *context, int isHigh, int row11Half) {
   if (UNLIKELY(!splitCache[isHigh])) {
      splitCache[isHigh] = (SplitCacheEntry*)malloc(sizeof(SplitCacheEntry) << SPLIT_CACHE_BITS);
      if (!splitCache[isHigh]) {
         fprintf(stderr, "Error: out of memory allocating split lookahead cache\n");
         exit(1);
      }
      /* contextLow/contextHigh use at most 40 bits (<< 8 gives 48 bits), so
      ** ~(uint64_t)0 is never a valid key and serves as the empty sentinel. */
      for (size_t i = 0; i < ((size_t)1 << SPLIT_CACHE_BITS); i++)
         splitCache[isHigh][i].key = ~(uint64_t)0;
   }
   const uint64_t key = ((isHigh ? context->contextHigh : context->contextLow) << 8) | (uint64_t)row11Half;
   /* 0x9E3779B97F4A7C15ULL = floor(2^64 / phi), Knuth's golden-ratio
   ** multiplicative hash constant, mixing key bits into the upper index bits. */
   uint64_t hash = key * 0x9E3779B97F4A7C15ULL;
   SplitCacheEntry *entry = &splitCache[isHigh][hash >> (64 - SPLIT_CACHE_BITS)];
   if (entry->key != key) {
      computeSplitHalfSet(context, isHigh, row11Half, entry->overlapSet);
      entry->key = key;
   }
   return entry->overlapSet;
}

static void invalidateSplitLAContext(int rowIndex) {
   if (rowIndex < splitLAContextCapacity)
      splitLAContextList[rowIndex]->isBuilt = 0;
}

static void invalidateAllSplitLAContexts(void) {
   for (int i = 0; i < splitLAContextCapacity; ++i)
      splitLAContextList[i]->isBuilt = 0;
}

static int lookAheadSplit(row *pRows, int a, int pPhase) {
#ifndef QSIMPLE
   if (TRIPLEOFF(pPhase) == PERIOD) return lookAheadBasic(pRows, a, pPhase);
#elif 3*OFFSET == PERIOD
   return lookAheadBasic(pRows, a, pPhase);
#endif
   SplitLAContext *context = getSplitLAContext(a);
   if (UNLIKELY(!context->isBuilt)) buildSplitLAContext(context, pRows, a, pPhase);
   const int candidate = pRows[a];
   const int candLow = candidate & LOW_RESULT_MASK;
   const int candHigh = candidate >> LOW_RESULT_BITS;
   /* row11: evolve(a1, a2, row11) = candidate; overlaps that both halves allow */
   int commonOverlaps = lowHalfMasks[((size_t)context->lowA << LOW_RESULT_BITS) | candLow]
                      & highHalfMasks[((size_t)context->highA << HIGH_RESULT_BITS) | candHigh];
   if (!commonOverlaps) return 0;
   const uint16_t *offsetsLow = lowHalfOffsets + (size_t)context->lowA * LOW_OFFSETS_PER_PAIR + (candLow << 2);
   const uint16_t *offsetsHigh = highHalfOffsets + (size_t)context->highA * HIGH_OFFSETS_PER_PAIR + (candHigh << 2);
   const uint8_t *rowsLow = lowHalfRows + ((size_t)context->lowA << LOW_HALF_BITS);
   const uint8_t *rowsHigh = highHalfRows + ((size_t)context->highA << HIGH_HALF_BITS);
   for (int overlap11 = 0; overlap11 < 4; overlap11++) {
      if (!((commonOverlaps >> overlap11) & 1)) continue;
      uint64_t unionLow[OVERLAP_SET_WORDS] = {0};
      uint64_t unionHigh[OVERLAP_SET_WORDS] = {0};
      for (int i = offsetsLow[overlap11]; i < offsetsLow[overlap11 + 1]; i++) {
         const uint64_t *halfSet = getSplitHalfSet(context, 0, rowsLow[i]);
         for (int word = 0; word < OVERLAP_SET_WORDS; word++) unionLow[word] |= halfSet[word];
      }
      for (int i = offsetsHigh[overlap11]; i < offsetsHigh[overlap11 + 1]; i++) {
         const uint64_t *halfSet = getSplitHalfSet(context, 1, rowsHigh[i]);
         for (int word = 0; word < OVERLAP_SET_WORDS; word++) unionHigh[word] |= halfSet[word];
      }
      uint64_t anyMatch = 0;
      for (int word = 0; word < OVERLAP_SET_WORDS; word++) anyMatch |= unionLow[word] & unionHigh[word];
      if (anyMatch) return 1;
   }
   return 0;
}

int lookAhead(row *pRows, int a, int pPhase){
   if (params[P_LOOKAHEAD] == LA_BASIC)
      return lookAheadBasic(pRows, a, PPHASE_ARG);
   #ifdef LA_VERIFY
   {
      int newResult = (params[P_LOOKAHEAD] == LA_SPLIT)
         ? lookAheadSplit(pRows, a, PPHASE_ARG)
         : lookAheadWithContext(pRows, a, PPHASE_ARG);
      int basicResult = lookAheadBasic(pRows, a, PPHASE_ARG);
      if (newResult != basicResult) {
         fprintf(stderr, "LOOKAHEAD MISMATCH method=%s new=%d basic=%d\n",
                 params[P_LOOKAHEAD] == LA_SPLIT ? "split" : "context",
                 newResult, basicResult);
         abort();
      }
      return newResult;
   }
   #else
   if (params[P_LOOKAHEAD] == LA_SPLIT)
      return lookAheadSplit(pRows, a, PPHASE_ARG);
   return lookAheadWithContext(pRows, a, PPHASE_ARG);
   #endif
}

/* Testing for subperiodic patterns
**
** For each possible phase of the ship, equivRow[0][phase] gives the row that 
** is equivalent if the pattern is subperiodic with a specified period.
** equivRow[1] is necessary if gcd(period,offset) has two distinct prime 
** divisors, as two subperiods need to be tested (e.g., if speed == 6c/12, we
** must test subperiods 4 and 6).
*/

#ifndef QSIMPLE

int equivRow[2][MAXPERIOD];

int smallestDivisor(int b){
   int c = 2;
   while (b % c) ++c;
   return c;
}

void makeEqRows(int maxFactor, int divNum){
   int tempEquivRow[MAXPERIOD];
   int i,j;
   for (i = 0; i < period; ++i){
      tempEquivRow[i] = i;
      for (j = 0; j < maxFactor; ++j){
         tempEquivRow[i] += backOff[tempEquivRow[i] % period];
      }
      tempEquivRow[i] -= offset * maxFactor + i;
      equivRow[divNum][i] = tempEquivRow[i];
   }
   for (i = 0; i < period; ++i){     /* make equivRow[i] negative if possible */
      if (tempEquivRow[i] > 0){
         equivRow[divNum][i + tempEquivRow[i]] = -1 * tempEquivRow[i];
      }
   }
}

/* make phase tables for determining equivalent subperiodic rows */
void makeSubperiodTables(void){
   if (gcd(period,offset) > 1){
      int div1 = smallestDivisor(gcd(period,offset));
      makeEqRows(period / div1,0);
      int div2 = gcd(period,offset);
      while (div2 % div1 == 0) div2 /= div1;
      if (div2 != 1)
         makeEqRows(period / smallestDivisor(div2),1);
      else                                /* If gcd(period,offset) has only one prime divisor, just  */
         makeEqRows(period / div1,1);     /* reuse it.  We don't run the subperiod check very often. */
   }
}

int subperiodTest(node x, int divNum, row *pRows, int nodeRow, uint32_t lastRow){
   int i,a;
   node y,z;
   
   int pPhase;
   
   pPhase = (peekPhase(x) + lastRow - nodeRow) % period + period;
   a = lastRow;   /* lastRow == 0 when calling from queue */
   while (equivRow[divNum][pPhase % period] >= 0){
      pPhase--;
      a--;
   }
   
   if (pRows != NULL){
      int b = a + equivRow[divNum][pPhase % period];
      
      while (b > nodeRow){
         if (pRows[a] != pRows[b])
            return 0;
         a -= period;
         b -= period;
      }
      z = x;
      for (i=0; i < (nodeRow - b); i++) z = PARENT(z);
      
      if (a > nodeRow){
         if (pRows[a] != ROW(z))
            return 0;
         a -= period;
         for (i=0; i < period; i++)
            z = PARENT(z);
      }
      y = x;
      for (i=0; i < (nodeRow - a); i++)
         y = PARENT(y);
   }
   else {
      y = x;
      for (i=0; i < -1 * a; i++)
         y = PARENT(y);
      z = y;
      for (i=0; i < -1 * equivRow[divNum][pPhase % period]; i++)
         z = PARENT(z);
   }
   
   while (z != 0){
      if (ROW(y) != ROW(z))
         return 0;
      
      for (i=0; i < period; i++){
         y = PARENT(y);
         z = PARENT(z);
      }
   }
   return 1;
}

int subperiodic(node x, row *pRows, int nodeRow, uint32_t lastRow){
   if (!params[P_FULLPERIOD] || gcd(period,offset) == 1)
      return 0;
   
   if (subperiodTest(x,0,pRows,nodeRow,lastRow) || subperiodTest(x,1,pRows,nodeRow,lastRow))
      return 1;
   
   return 0;
}

#endif

/* One decode buffer per pRows[] index (depth) so candidate lists survive
** while deeper rows are explored in depthFirst().  Only allocated when
** TABLE_FACTORED is active; non-factored modes return direct gInd3 pointers. */
static _Thread_local uint16_t **depthDecodeBufs;
static _Thread_local int depthDecodeCap;

static uint16_t *getDepthDecodeBuf(int rowIndex) {
   if (params[P_TABLEMODE] != TABLE_FACTORED)
      return NULL;
   if (UNLIKELY(rowIndex >= depthDecodeCap)) {
      int ncap = depthDecodeCap ? depthDecodeCap : 64;
      while (ncap <= rowIndex) ncap *= 2;
      uint16_t **newBufs = (uint16_t**)realloc(depthDecodeBufs, (size_t)ncap * sizeof(*newBufs));
      if (!newBufs) {
         fprintf(stderr, "Error: out of memory allocating depth decode buffers\n");
         exit(1);
      }
      memset(newBufs + depthDecodeCap, 0, (size_t)(ncap - depthDecodeCap) * sizeof(*newBufs));
      depthDecodeBufs = newBufs;
      depthDecodeCap = ncap;
   }
   if (!depthDecodeBufs[rowIndex]) {
      depthDecodeBufs[rowIndex] = (uint16_t*)malloc(DECODE_CAP * sizeof(uint16_t));
      if (!depthDecodeBufs[rowIndex]) {
         fprintf(stderr, "Error: out of memory allocating depth decode buffer\n");
         exit(1);
      }
   }
   return depthDecodeBufs[rowIndex];
}

/* 
** process() dequeues the node at the head of the queue and enqueues any valid
** child nodes.  Spaceships are detected by a call to terminal().
*/

void process(node theNode)
{
   long long int i;
   int firstRow = 0;
   int numRows;
   int matchFlag = 1;
   node x = theNode;
   int pPhase = peekPhase(x);
   const row *riStart;
   row pRows[2*MAXPERIOD + 2];
   int currRow = 2*period + 1;
   for (i = currRow - 1; i >= 0; --i){
      pRows[i] = ROW(x);
      x = PARENT(x);
   }
   invalidateLAContext(currRow);   /* new parent node: forget cached lookahead context */
   
   ++pPhase;
   if (pPhase == period) pPhase = 0;
   
   getoffsetcount( pRows[currRow - 2 * PERIOD],
                   pRows[currRow - PERIOD],
                   pRows[currRow - PERIOD + BACKOFF(pPhase)],
                   &riStart,
                   &numRows,
                   getDepthDecodeBuf(currRow) );
   
   /* we just ran dequeue() which changed DeepQHead so */
   /* we need to look at the previous head location    */
   uint32_t deepIndex = deepRowIndices[oldDeepQHead];
   
   if (theNode == 0){
      firstRow = 1;
   }
   else if (deepIndex > 1){  /* This means we have a saved extension for this node */
      
      /* Sanity check: do the extension rows match the node rows? */
      node y = theNode;
      for (i = 0; i < 2*period; ++i){
         uint16_t startRow = deepRows[deepIndex][1] + 1;
         if (deepRows[deepIndex][startRow - i] != ROW(y)){
            fprintf(stderr, "Warning: non-matching rows detected at node %u in process()\n",theNode);
            matchFlag = 0;
            free(deepRows[deepIndex]);
            deepRows[deepIndex] = 0;
            break;
         }
         y = PARENT(y);
      }
      
      if (matchFlag){
         uint16_t deepStart = deepRows[deepIndex][1] + 2;
         ++deepRows[deepIndex][1];
         int dropped = 0;
         
         while (firstRow < numRows && riStart[firstRow] != deepRows[deepIndex][deepStart])
            ++firstRow;
         /* Sanity check: does some valid successor row match the saved row? */
         if (firstRow == numRows){   /* saved row is not a valid successor: drop the extension */
            fprintf(stderr, "Warning: invalid extension row at node %u in process()\n", theNode);
            free(deepRows[deepIndex]);
            deepRows[deepIndex] = 0;
            firstRow = 0;
            dropped = 1;
         }
         else if (!isVisited(theNode, riStart[firstRow])){
            enqueue(theNode, riStart[firstRow]);
            if (aborting) return;
            deepRowIndices[deepQTail - 1] = deepIndex;
            if (currentDepth() > longest){
               if (params[P_LONGEST]) bufferPattern(qTail-1, NULL, 0, 0, 0);
               longest = currentDepth();
            }
            if (terminal(qTail-1) && !terminal(PARENT(qTail-1))) success(qTail-1, NULL, 0, 0);
            setVisited(qTail - 1);
            if (deepRows[deepIndex][1] > deepRows[deepIndex][0]){
               deepRowIndices[deepQTail - 1] = 0;
            }
         }
         else     /* flag extension for elimination if it produces a previously seen node */
            deepRows[deepIndex][1] = deepRows[deepIndex][0] + 1;  /* extension will be eliminated by subsequent length check */
         
         if (!dropped){
            /* eliminate extension if it gets too short */
            if (deepRows[deepIndex][1] > deepRows[deepIndex][0]){
               free(deepRows[deepIndex]);
               deepRows[deepIndex] = 0;
            }
            ++firstRow;
         }
      }
   }
   
   /* This is no longer in the queue, so we can clear it */
   deepRowIndices[oldDeepQHead] = 0;
   
   for (i = firstRow; i < numRows; ++i){
      pRows[currRow] = riStart[i];
      if (!isVisited(theNode, pRows[currRow]) && lookAhead(pRows, currRow, pPhase)){
         enqueue(theNode, pRows[currRow]);
         if (aborting) return;
         if (currentDepth() > longest){
            if (params[P_LONGEST]) bufferPattern(qTail-1, NULL, 0, 0, 0);
            longest = currentDepth();
         }
         if (terminal(qTail-1) && !terminal(PARENT(qTail-1))) success(qTail-1, NULL, 0, 0);
         setVisited(qTail - 1);
      }
   }
}

int reloadDepthFirst(uint16_t startRow, int pPhase, uint16_t howDeep, row *pRows, const uint16_t **pIndGen, int *pRemainGen, row *pRowsGen){
   uint16_t currRow = startRow;
   
   /* Return value if length of extension is greater than deepening amount */
   if (pRows[0] >= howDeep + pRows[1]) return 1;
   
   memcpy(pRowsGen + startRow, pRows + 2 + pRows[1], (pRows[0] - pRows[1] + 1) * (long long)sizeof(*pRowsGen));
   
   for (currRow = startRow; currRow <= startRow + (pRows[0] - pRows[1]); ++currRow){
      getoffsetcount( pRowsGen[currRow - 2 * PERIOD],
                      pRowsGen[currRow - PERIOD],
                      pRowsGen[currRow - PERIOD + BACKOFF(pPhase)],
                      &(pIndGen[currRow]),
                      &(pRemainGen[currRow]),
                      getDepthDecodeBuf(currRow) );
      
      pIndGen[currRow] += pRemainGen[currRow];
      
      while (pRemainGen[currRow] > 0 && *(pIndGen[currRow] - pRemainGen[currRow]) != pRowsGen[currRow])
         --pRemainGen[currRow];
      if (pRemainGen[currRow] == 0)
         return -1;
      --pRemainGen[currRow];
      
      ++pPhase;
      if (pPhase == period) pPhase = 0;
   }
   return 0;
}

int depthFirst(node theNode, uint16_t howDeep, const uint16_t **pInd, int *pRemain, row *pRows, _Atomic int *remainingItems, _Atomic int *forceExit, _Atomic int *passed){
   int pPhase = peekPhase(theNode);
   node x = theNode;
   uint32_t startRow = 2*PERIOD + 1;
   uint32_t currRow = startRow;

   invalidateAllLAContexts();   /* new node: forget all cached lookahead contexts */
   long nodeDepth = 1;  /* Depth of theNode, for tracking the longest partial reached while deepening */
   for (node y = theNode; y != 0; y = PARENT(y)) nodeDepth++;
   
   int i;
   for (i = currRow - 1; i >= 0; --i){
      pRows[i] = ROW(x);
      x = PARENT(x);
   }
   ++pPhase;
   if (pPhase == period) pPhase = 0;
   
   /* Reload state if we have a previous extension */
   uint32_t theDeepIndex = deepRowIndices[deepQHead + theNode - qHead];
   if (theDeepIndex > 1){
      row *theDeepRows;
      #pragma omp critical(findDeepIndex)
      {
         theDeepRows = deepRows[theDeepIndex];
      }
      
      /* Sanity check: do the extension rows match the node rows? */
      int matchFlag = 1;
      node y = theNode;
      for (i = 0; i < 2*PERIOD; ++i){
         if (theDeepRows[theDeepRows[1] + 1 - i] != ROW(y)){
            fprintf(stderr, "Warning: non-matching rows detected at node %u in depthFirst()\n",theNode);
            matchFlag = 0;
            break;
         }
         y = PARENT(y);
      }
      
      int reload = matchFlag ? reloadDepthFirst( (uint16_t) startRow,
                                                 pPhase,
                                                 howDeep,
                                                 theDeepRows,
                                                 pInd,
                                                 pRemain,
                                                 pRows ) : -1;
      if (reload == 1)
         return 1;   /* Return if howDeep is less than the length of the previous extension */
      
      if (reload == 0){
         currRow = startRow   + theDeepRows[0]
                              - theDeepRows[1]
                              + 1;
         pPhase = (pPhase + currRow - startRow) % period;
      }
      else if (matchFlag)
         fprintf(stderr, "Warning: invalid extension row at node %u in depthFirst()\n",theNode);
      
      /* the extension is used up (or invalid): release its slot */
      #pragma omp critical(findDeepIndex)
      {
         free(deepRows[theDeepIndex]);
         deepRows[theDeepIndex] = 0;
      }
   }
   
   deepRowIndices[deepQHead + theNode - qHead] = 0;
   
   getoffsetcount( pRows[currRow - 2 * PERIOD],
                   pRows[currRow - PERIOD],
                   pRows[currRow - PERIOD + BACKOFF(pPhase)],
                   &(pInd[currRow]),
                   &(pRemain[currRow]),
                   getDepthDecodeBuf(currRow) );
   pInd[currRow] += pRemain[currRow];
   
   int earlyExit = MIN(params[P_NUMTHREADS], (int) (qTail - qHead)/4);
   for (;;){
      /* Back up if there are no rows left to check at this depth */
      if (!pRemain[currRow]){
         --currRow;
#ifndef QSIMPLE   /* The value of pPhase doesn't matter for QSIMPLE, so avoid calculating it in the main loop. */
         if (pPhase == 0) pPhase = period;
         --pPhase;
#endif
         if (currRow < startRow) return 0;
         
         continue;
      }

      /* Check next row with fixed-depth look ahead and add it if it passes */
      pRows[currRow] = *(pInd[currRow] - pRemain[currRow]);
      --pRemain[currRow];
      if (!lookAhead(pRows, currRow, pPhase))
         continue;

      ++currRow;
#ifndef QSIMPLE   /* The value of pPhase doesn't matter for QSIMPLE, so avoid calculating it in the main loop. */
      ++pPhase;
      if (pPhase == period) pPhase = 0;
#endif
      invalidateLAContext((int)currRow);   /* entering a new node: its lookahead context must be rebuilt */
      
      /* Deepening can reach further than the BFS queue (and if every branch
      ** then dies, the search ends before the queue ever gets there). */
      long currentDeepDepth = nodeDepth + (long)(currRow - startRow);
      if (currentDeepDepth > atomic_load_explicit(&longest, memory_order_relaxed)) {
         #pragma omp critical(printWhileDeepening)
         {
            if (currentDeepDepth > atomic_load_explicit(&longest, memory_order_relaxed)) {
               if (params[P_LONGEST]) bufferPattern(theNode, pRows, startRow - 1, currRow - 1, 0);
               atomic_store_explicit(&longest, (int)currentDeepDepth, memory_order_relaxed);
            }
         }
      }

      /* Test for early exit conditions */
      if ( atomic_load_explicit(forceExit, memory_order_relaxed)
           || (   params[P_EARLYEXIT]
               && atomic_load_explicit(remainingItems, memory_order_relaxed) < earlyExit
               && atomic_load_explicit(passed, memory_order_relaxed) ) )
         {
         deepRowIndices[deepQHead + theNode - qHead] = 1;   /* flag as success without saving extension rows */
         int earlyExitHowDeep = currRow - startRow - 1;
         if (earlyExitHowDeep >= params[P_MINEXTENSION])
            saveDepthFirst(theNode, startRow, earlyExitHowDeep, pRows);
         return 1;
      }
      
      /* Check if we reached the desired depth. If so,  
         check if the result is a complete spaceship */
      if (currRow > startRow + howDeep){
         /* Increment successful depth-first counter (used in early exit check) */
         atomic_fetch_add_explicit(passed, 1, memory_order_relaxed);

         /* Flag that an extension was found. This value will be changed by saveDepthFirst() */
         deepRowIndices[deepQHead + theNode - qHead] = 1;
         
         /* Save the extension if it is long enough */
         if (howDeep >= params[P_MINEXTENSION]){
            saveDepthFirst(theNode, startRow, howDeep, pRows);
         }
         
         /* Check if the extension represents a spaceship */
         if (params[P_PRINTDEEP] == 0) return 1;
         for (i = 1; i <= PERIOD; ++i){
            if (pRows[currRow - i]) return 1;
         }
         currRow -= PERIOD;
         for (i = 1; i <= PERIOD; ++i){
            if (causesBirth[pRows[currRow - i]]) return 1;
         }
         
         /* If we got here, then we found a spaceship! */
         #pragma omp critical(printWhileDeepening)
         {
            success(theNode, pRows, startRow - 1, currRow + PERIOD - 1);
         }
         if (aborting)  /* Flag for early exit if the desired number of ships has been found */
            atomic_store_explicit(forceExit, 1, memory_order_seq_cst);
         return 1;
      }
      
      /* Get the list of successor rows based on the newly added row */
      getoffsetcount( pRows[currRow - 2 * PERIOD],
                      pRows[currRow - PERIOD],
                      pRows[currRow - PERIOD + BACKOFF(pPhase)],
                      &(pInd[currRow]),
                      &(pRemain[currRow]),
                      getDepthDecodeBuf(currRow) );
      pInd[currRow] += pRemain[currRow];
   }
}

int main(int argc, char *argv[]){
   printf("%s\n",BANNER);
   
   setDefaultParams();
   parseOptions(argc, argv);
   searchSetup();
   
   printf("Starting search\n");
   fflush(stdout);
   
   breadthFirst();
   
   finalReport();
   
   return 0;
}
