/*--------------------------------------------------------------------------*/
/*-------------------- File CoreDPBinaryKnapsackSolver.h -------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the *concrete* class CoreDPBinaryKnapsackSolver, an exact
 * Solver for the (pure or mixed) 0-1 Knapsack encoded by a
 * BinaryKnapsackBlock, based on the enumeration of the non-dominated states
 * around the break item rather than on the full table of
 * DPBinaryKnapsackSolver.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __CoreDPBinaryKnapsackSolver
 #define __CoreDPBinaryKnapsackSolver
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <cmath>

#include "BinaryKnapsackSolver.h"

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE & USING -----------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*------------------- CLASS CoreDPBinaryKnapsackSolver ---------------------*/
/*--------------------------------------------------------------------------*/
/// core / non-dominated-state Dynamic Programming Solver for the 0-1 Knapsack
/** Exact Solver for the BinaryKnapsackBlock
 * \f[
 *  \max \Big\{ \sum_{i=1}^n p_i x_i \;:\; \sum_{i=1}^n w_i x_i \leq C \,,\;
 *              x \in \{ 0 , 1 \}^n \Big\}
 * \f]
 * with integer weights, after the items with negative weight or profit are
 * complemented, the fixed ones removed and a minimization turned into a
 * maximization. With the items sorted by non-increasing efficiency
 * \f$ e_i = p_i / w_i \f$, the break item \f$ b \f$ is the first one that
 * does not fit when the items are taken in that order, and the break
 * solution takes the items \f$ 1 , \ldots , b - 1 \f$; its profit and weight
 * are \f$ \bar{p} \f$ and \f$ \bar{w} \f$. The Solver enumerates only the
 * deviations from the break solution, i.e., it removes items
 * \f$ i < b \f$ and adds items \f$ i \geq b \f$, expanding the items in the
 * order of their distance from \f$ b \f$ and keeping only the states
 * \f$ ( p , w ) \f$ (profit and weight of a partial solution) that no other
 * state dominates (\f$ p' \geq p \f$ and \f$ w' \leq w \f$), as in the
 * MINKNAP algorithm [D. Pisinger, "A minimal algorithm for the 0-1 knapsack
 * problem", Operations Research 45(5):758-767, 1997]. A state is pruned by
 * the continuous (Dantzig) bound of what is left of it, and the whole
 * enumeration stops when the incumbent reaches a ceiling: the bound
 * \f$ U_2 \f$ of [S. Martello, P. Toth, "An upper bound for the zero-one
 * knapsack problem and a branch and bound algorithm", European Journal of
 * Operational Research 1(3):169-175, 1977], i.e., the larger of the two
 * continuous bounds with \f$ x_b = 0 \f$ and with \f$ x_b = 1 \f$, or
 * the surrogate bound below if smaller. The memory is that of the states, not
 * the \f$ O( n C ) \f$ of the full table, which makes the Solver usable on
 * instances with a large capacity.
 *
 * On top of the enumeration are the components of COMBO [S. Martello,
 * D. Pisinger, P. Toth, "Dynamic programming and strong bounds for the 0-1
 * knapsack problem", Management Science 45(3):414-424, 1999] and of RECORD
 * [R. F. F. da Silva, T. A. de Queiroz, R. C. S. Schouery, "Solving hard
 * instances from knapsack and bounded knapsack problems: a new
 * state-of-the-art solver", arXiv:2604.05232, 2026], most of which can be
 * switched off by a parameter and none of which changes the optimum:
 *
 * - the surrogate relaxation of the capacity and of a cardinality
 *   constraint \f$ \sum_i x_i = k \f$, which is used when the number of
 *   items of an improving solution can only be \f$ b - 1 \f$ or \f$ b \f$
 *   (with 1-based indices) and gives, for a multiplier \f$ s \f$ of the
 *   right sign,
 *   \f[
 *    \max \Big\{ \sum_i p_i x_i \;:\; \sum_i ( w_i + s ) x_i \leq C + s k
 *                \,,\; x \in [ 0 , 1 ]^n \Big\} \,,
 *   \f]
 *   minimized over the integer \f$ s \f$ by a binary search on its
 *   gradient [see intSurrogate, intSurrTrigger and intSurrAdapt];
 *
 * - the reduction of [R. S. Dembo, P. L. Hammer, "A reduction algorithm for
 *   knapsack problems", Methods of Operations Research 36:49-60, 1980],
 *   which fixes at its value in the break solution an item \f$ i \f$ whose
 *   bound
 *   \f[
 *    \bar{p} \pm p_i + ( C - \bar{w} \mp w_i ) \, e_b
 *   \f]
 *   (+ for \f$ i \geq b \f$, - for \f$ i < b \f$) cannot beat the
 *   incumbent [see intReductionFix and intLazyCore];
 *
 * - as in RECORD, the fixing of the items that an item already found
 *   useless dominates [see intDominanceFix], the check that skips an item
 *   whose expansion cannot produce a state [see intDPExtension], the
 *   division of the capacity by the greatest common divisor of the weights
 *   (and of the values by that of the profits), and the aggregation of
 *   identical items into one item with a multiplicity;
 *
 * - the heuristics that give the first incumbent (the greedy fill after the
 *   break solution, the same after dropping item \f$ b - 1 \f$, and the
 *   same after dropping the least efficient taken items until \f$ b \f$
 *   fits), and those run during the enumeration [see intPrimalHeur]: the
 *   completion of a state by each single unprocessed item (PH), by a pair
 *   of them (TPH, on small sets of pairs), by every subset of \f$ k \f$
 *   random unprocessed items with \f$ 20 \, k \, 2^k \f$ at most the
 *   number of states (SSPH), by a sample of the unprocessed items after
 *   each expansion (SPH), and the greedy completion of a new incumbent
 *   (GCH).
 *
 * The quickselect of the break item, and of the critical item of the
 * surrogate relaxation, is that of [E. Balas, E. Zemel, "An algorithm for
 * large zero-one knapsack problems", Operations Research 28(5):1130-1154,
 * 1980]. The certificates of intReopt that avoid a solve after a
 * Modification are our construction, argued at the parameter.
 *
 * With intMaxSol > 1 [see BinaryKnapsackSolver::new_var_solution()], the
 * pool of the solutions is made of the packings that the solve meets: each
 * incumbent that a better one replaces (the first one being the best of
 * the initial heuristics), the solution of the small core of intLazyCore,
 * the previous solution repaired (see intReopt), and the solutions of the
 * last pool still feasible for the new data, priced again. Pruning, fixing
 * and the ceiling are those of the optimum alone, so that the run is the
 * same: the first solution is optimal, the others are feasible, distinct
 * and by non-increasing value, but they need not be the second best, the
 * third best and so on. Only in the pure 0-1 case; the Solver deriving
 * from this one with their own engine (COMBO, RECORD) add to their optimum
 * the previous solution and the last pool only.
 *
 * The continuous variables of the BinaryKnapsackBlock are handled by
 * combining the frontier of the integer states with the fractional fill of
 * the continuous part. All the state is in the object, so that distinct
 * Solvers can run concurrently on distinct Blocks.
 *
 * The class derives from BinaryKnapsackSolver rather than from
 * DPBinaryKnapsackSolver since the latter needs the last column of the full
 * table and the predecessors of every item, which are what the enumeration
 * of the states avoids storing. */

class CoreDPBinaryKnapsackSolver : public BinaryKnapsackSolver {

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/

 /// tolerance for the integrality of the weights (must be integers)

 static constexpr double WeightIntegrality = 1e-06;

 /// public enum for the int algorithmic parameters

 enum int_par_type_CDPBKSlv {
  intReopt = intLastAlgPar ,     ///< reoptimization level
  intSurrogate ,                 ///< surrogate relaxation: off / bound / solve
  intSurrTrigger ,               ///< frontier size that triggers it
  intSurrAdapt ,                 ///< adaptive rules of the surrogate
  intDPExtension ,               ///< guarded DP extension on / off
  intDominanceFix ,              ///< fixing by dominance on / off
  intReductionFix ,              ///< Dembo-Hammer reduction fixing on / off
  intPrimalHeur ,                ///< primal heuristics during the enumeration
  intLazyCore ,                  ///< fixed core around the break item
  intUseCutOff ,                 ///< whether the cutoffs stop the solve
  intEpsDomination ,             ///< how dblDomEps is spent
  intLastCDPBKSlvPar             ///< first allowed new int par for derived
  };

 /// public enum for the double algorithmic parameters

 enum dbl_par_type_CDPBKSlv {
  dblDomEps = dblLastAlgPar ,    ///< the error the solve may make
  dblDomAcc ,                    ///< the share of the accuracy it may use
  dblLastCDPBKSlvPar             ///< first allowed new double par for derived
  };

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/

 CoreDPBinaryKnapsackSolver() : BinaryKnapsackSolver() , f_C( 0 ) ,
                                f_obj( - Inf< double >() ) , f_reopt( 0 ) ,
                                f_surrogate( 2 ) , f_surr_trigger( 2000 ) ,
                                f_surr_adapt( 1 ) , f_rec_left( 0 ) ,
                                f_state_cap( -1 ) , f_dp_ext( 1 ) ,
                                f_dom_fix( 2 ) , f_red_fix( 1 ) , f_heur( 1 ) ,
                                f_lazy_core( 1 ) , f_use_cut( 0 ) ,
                                f_eps_dom( 0 ) , f_prev_valid( false )
  { f_relax_data = false; }

 ~CoreDPBinaryKnapsackSolver() override = default;

/*--------------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/

 using BinaryKnapsackSolver::set_par;  // keep the other set_par() visible
 using BinaryKnapsackSolver::get_int_par;

 /// set the int parameters of CoreDPBinaryKnapsackSolver
 /** Set the int parameters specific of CoreDPBinaryKnapsackSolver:
  *
  * - intReopt [0]: how much of the previous solve is reused by the next one
  *   after a change of the data. 0 = none, every solve starts from scratch;
  *   1 = the previous optimal solution \f$ \bar{x} \f$, repaired to the new
  *   data (fixings enforced, the items whose sign makes them never or always
  *   profitable set accordingly, and the least efficient taken items dropped
  *   until \f$ \sum_i w_i \bar{x}_i \leq C \f$), seeds the incumbent of the
  *   core enumeration: every state whose bound cannot beat
  *   \f$ \sum_i p_i \bar{x}_i \f$ is pruned from the start, and
  *   \f$ \bar{x} \f$ itself is returned when nothing beats it; 2 = as 1,
  *   and moreover no solve at all when the changes since the last solve
  *   cannot have made any other solution better than \f$ \bar{x} \f$: same
  *   core items, a capacity no larger, no weight smaller, \f$ \bar{x} \f$
  *   still fitting, no taken item with less profit and no other one with
  *   more; 3 = as 2, and moreover no solve also when some taken item lost
  *   profit, or some other one gained profit or lost weight, if for each such
  *   item \f$ k \f$ the Lagrangian bound of the new data with
  *   \f$ x_k = 1 - \bar{x}_k \f$, i.e.,
  *   \f[
  *    \lambda C + ( p_k - \lambda w_k ) ( 1 - \bar{x}_k )
  *    + \sum_{i \neq k} \max \{ 0 , p_i - \lambda w_i \}
  *   \f]
  *   with \f$ \lambda \f$ the efficiency of the break item, cannot beat
  *   \f$ \bar{x} \f$ (since the other items did not change in a way that
  *   favours any solution against \f$ \bar{x} \f$, a better solution must
  *   flip one of them); after a few failures in a row this
  *   test is skipped for a number of solves that doubles with each further
  *   failure; 4 = as 3, and moreover an item \f$ k \f$ whose Lagrangian
  *   bound beats \f$ \bar{x} \f$ is tried again with the Martello-Toth
  *   bound with \f$ x_k = 1 - \bar{x}_k \f$, i.e., the larger of the two
  *   continuous bounds with the critical item also fixed to 0 and to 1,
  *   which costs one sort of the items by efficiency and a pass over them
  *   per item, but sees that an item as large as (say) the capacity is
  *   either taken whole or not at all, as in the subproblems of the
  *   Lagrangian relaxation of facility location problems; 5 = as 4, the
  *   conditions being checked on the original items rather than on the
  *   core, so that the certificate survives a change of the core: an item
  *   fixed since the last solve has to be fixed at its value in
  *   \f$ \bar{x} \f$, an item unfixed since is one more item whose flip
  *   has to be excluded by the bounds, and the items outside the new core
  *   have to take there their value in \f$ \bar{x} \f$ (as at the nodes
  *   of a branch-and-bound, or when a datum changes sign). Only the pure
  *   0-1 case (no continuous variable) is warm started. The certificates
  *   of the levels 2 to 5 are our construction: each level only adds
  *   sufficient conditions for \f$ \bar{x} \f$ to be optimal for the new
  *   data, hence the optimum is the same as that of 0.
  *
  * The following ones switch the components of the core enumeration, all
  * exact (they change the running time, never the optimum), so that the
  * choice can be made per instance:
  *
  * - intSurrogate [2]: the surrogate relaxation with a cardinality
  *   constraint; 0 = never, 1 = as a fractional bound, 2 = solved exactly
  *   by recursion, so that its optimum certifies and possibly raises the
  *   incumbent;
  *
  * - intSurrTrigger [2000]: the size of the Pareto frontier past which the
  *   surrogate relaxation is computed (below it the instance is easy and the
  *   relaxation would only add overhead);
  *
  * - intSurrAdapt [1]: the adaptive rules of the surrogate relaxation, a bit
  *   mask; bit 0 (+1) = the multiplier search starts from the end of its
  *   range where the surrogate reduces to the continuous relaxation, and
  *   stops there when the gradient says that the minimiser is that end (so
  *   that a surrogate adding nothing to the bound costs one or two
  *   evaluations instead of a whole binary search); bit 1 (+2) = the exact
  *   solve of the surrogate (intSurrogate = 2) runs on a budget of twice the
  *   states generated by the enumeration up to that point, falling back to
  *   the fractional surrogate bound when it runs out and retrying once the
  *   enumeration has doubled its states (off by default: a solve that would
  *   certify can need more than the budget, and the retries then cost more
  *   than they save);
  *
  * - intDPExtension [1]: the guarded DP extension, i.e., the read-only check
  *   that skips an item whose expansion could not produce any state;
  *
  * - intDominanceFix [2]: the fixing by dominance of the items that a copy
  *   of an already useless item dominates; 0 = never, 1 = each item is
  *   checked against the last useless item of its side, 2 = every useless
  *   item marks at once all the items still to be processed on its side
  *   that it dominates;
  *
  * - intReductionFix [1]: the Dembo-Hammer fixing of the items whose
  *   reduction bound cannot beat the incumbent;
  *
  * - intPrimalHeur [1]: the primal heuristics run during the enumeration
  *   (pairing, subset sampling and greedy completion);
  *
  * - intLazyCore [1]: the fixed core, on (1) or off (0). When on, the
  *   break item is found by quickselect instead of sorting the instance, and
  *   every item whose Dembo-Hammer bound cannot beat the break solution (or
  *   the given lower bound) is fixed at its break value; the core
  *   enumeration then runs on the remaining items only, or on the whole
  *   instance if they are more than half of it. This spares the sorting of
  *   the whole instance, which dominates the solve of the easy ones.
  *
  * The last two ones let the solve stop before the optimum is proven, and
  * are off by default:
  *
  * - intUseCutOff [0]: which cutoffs of Solver stop the solve of the pure
  *   0-1 case, a bit mask [see dblUpCutOff and dblLwCutOff]. With
  *   \f$ c \f$ the cutoff on the side of the bounds (dblLwCutOff for a
  *   maximization, dblUpCutOff for a minimization; the values here are in
  *   the maximization sense), bit 0 (+1) floors the incumbent of the core
  *   enumeration at \f$ c \f$ (with the previous solution, see intReopt,
  *   at the larger of the two): if no solution beats it, \f$ z^* \leq c
  *   \f$ is proven and compute() returns kCutOff, the bound being
  *   \f$ c \f$ and the solution the better of the previous one and of the
  *   greedy fill in order of efficiency. With \f$ c' \f$ the cutoff on
  *   the side of the solutions (dblUpCutOff for a maximization, dblLwCutOff
  *   for a minimization), bit 1 (+2) stops the enumeration as soon as the
  *   incumbent reaches \f$ c' \f$: if the optimum is not proven yet,
  *   compute() returns kCutOff, the solution is the incumbent and the bound
  *   the Dantzig one. COMBOBinaryKnapsackSolver and
  *   RECORDBinaryKnapsackSolver apply bit 0 alone;
  *
  * - intEpsDomination [0]: how the error \f$ \varepsilon \f$ of dblDomEps
  *   and dblDomAcc is spent by the core enumeration of the pure 0-1 case.
  *   0: a state, and the fixing of an item by the reduction or by
  *   dominance, is cut when its bound is below \f$ z + \max\{ \delta ,
  *   \varepsilon \} \f$, with \f$ z \f$ the incumbent and \f$ \delta
  *   \f$ the margin of an improving solution (the gcd of the profits, if
  *   integer), and the enumeration stops when \f$ z \f$ is within
  *   \f$ \varepsilon \f$ of the ceiling: every subtree so cut is worth
  *   at most its bound \f$ B < z + \varepsilon \f$, hence \f$ z^* \leq
  *   \max\{ z , \bar{B} \} \f$, \f$ \bar{B} \f$ the largest bound
  *   cut only by the widening (i.e., not below \f$ z + \delta \f$), and
  *   the error is \f$ \max\{ \bar{B} - z , 0 \} < \varepsilon \f$.
  *   1: the cuts use \f$ \varepsilon / 2 \f$, and in the merge by weight
  *   a state is also removed when its profit is not larger than that of
  *   the last state kept plus \f$ \sigma = \varepsilon / ( 2 n ) \f$,
  *   \f$ n \f$ the units of the core: the kept state dominates it within
  *   the excess \f$ e \leq \sigma \f$ of its profit, and each merge adds
  *   the largest such \f$ e \f$ to the error, at most \f$ \varepsilon /
  *   2 \f$ in all. In both cases get_ub() - get_lb() is the error so
  *   measured, which is small when the widening cuts little even if
  *   \f$ \varepsilon \f$ is large, and compute() returns kOK. */

 void set_par( idx_type par , int value ) override {
  if( ( par >= intReopt ) && ( par < intLastCDPBKSlvPar ) )
   *int_par_ptr( par ) = value;
  else
   BinaryKnapsackSolver::set_par( par , value );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type get_num_int_par( void ) const override {
  return( idx_type( intLastCDPBKSlvPar ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] int get_int_par( idx_type par ) const override {
  if( ( par >= intReopt ) && ( par < intLastCDPBKSlvPar ) )
   return( *const_cast< CoreDPBinaryKnapsackSolver * >( this )->int_par_ptr(
                                                                     par ) );
  return( BinaryKnapsackSolver::get_int_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override {
  static constexpr int dflt[] = { 0 , 2 , 2000 , 1 , 1 , 2 , 1 , 1 , 1 , 0 ,
                                  0 };
  if( ( par >= intReopt ) && ( par < intLastCDPBKSlvPar ) )
   return( dflt[ par - intReopt ] );
  return( BinaryKnapsackSolver::get_dflt_int_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override {
  for( idx_type i = intReopt ; i < intLastCDPBKSlvPar ; ++i )
   if( name == par_names()[ i - intReopt ] )
    return( i );
  return( BinaryKnapsackSolver::int_par_str2idx( name ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::string & int_par_idx2str( idx_type idx )
  const override {
  if( ( idx >= intReopt ) && ( idx < intLastCDPBKSlvPar ) )
   return( par_names()[ idx - intReopt ] );
  return( BinaryKnapsackSolver::int_par_idx2str( idx ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 using BinaryKnapsackSolver::get_dbl_par;

 /// set the double parameters of CoreDPBinaryKnapsackSolver
 /** The error that the core enumeration of the pure 0-1 case may make
  * [see intEpsDomination], with the names and the meaning of those of the
  * dynamic programs of UCBlock:
  *
  * - dblDomEps [0]: the error \f$ \varepsilon \f$; 0 (the default) keeps
  *   the solve exact, and a negative value is 0;
  *
  * - dblDomAcc [0]: \f$ \theta \f$; when positive, \f$ \varepsilon \f$ is
  *   the larger of dblDomEps and \f$ \theta \f$ times the accuracy asked to
  *   the Solver, i.e., the larger of dblAbsAcc (if finite) and of dblRelAcc
  *   times \f$ \max\{ | v | , 1 \} \f$, \f$ v \f$ a lower bound on the
  *   absolute value of the optimum that the greedy packing and the Dantzig
  *   bound give (0 if they differ in sign), as a LagBFunction passes them
  *   on from the Solver of its dual.
  *
  * dblRelAcc, dblAbsAcc, dblUpCutOff and dblLwCutOff are kept for the use
  * above and for intUseCutOff; the others go to Solver. */

 void set_par( idx_type par , double value ) override {
  switch( par ) {
   case( dblDomEps ): f_dom_eps = std::max( value , 0.0 ); return;
   case( dblDomAcc ): f_dom_acc = std::max( value , 0.0 ); return;
   case( dblRelAcc ): f_rel_acc = value; return;
   case( dblAbsAcc ): f_abs_acc = value; return;
   case( dblUpCutOff ): f_up_cut = value; return;
   case( dblLwCutOff ): f_lw_cut = value; return;
   }
  BinaryKnapsackSolver::set_par( par , value );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type get_num_dbl_par( void ) const override {
  return( idx_type( dblLastCDPBKSlvPar ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] double get_dbl_par( idx_type par ) const override {
  switch( par ) {
   case( dblDomEps ): return( f_dom_eps );
   case( dblDomAcc ): return( f_dom_acc );
   case( dblRelAcc ): return( f_rel_acc );
   case( dblAbsAcc ): return( f_abs_acc );
   case( dblUpCutOff ): return( f_up_cut );
   case( dblLwCutOff ): return( f_lw_cut );
   }
  return( BinaryKnapsackSolver::get_dbl_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] double get_dflt_dbl_par( idx_type par ) const override {
  if( ( par == dblDomEps ) || ( par == dblDomAcc ) )
   return( 0 );
  return( BinaryKnapsackSolver::get_dflt_dbl_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type dbl_par_str2idx( const std::string & name )
  const override {
  if( name == "dblDomEps" )
   return( dblDomEps );
  if( name == "dblDomAcc" )
   return( dblDomAcc );
  return( BinaryKnapsackSolver::dbl_par_str2idx( name ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::string & dbl_par_idx2str( idx_type idx )
  const override {
  static const std::string names[] = { "dblDomEps" , "dblDomAcc" };
  if( ( idx >= dblDomEps ) && ( idx < dblLastCDPBKSlvPar ) )
   return( names[ idx - dblDomEps ] );
  return( BinaryKnapsackSolver::dbl_par_idx2str( idx ) );
  }

/*--------------------------------------------------------------------------*/
/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
/*--------------------------------------------------------------------------*/

 /// solve the 0-1 knapsack encoded in the BinaryKnapsackBlock
 /** The BinaryKnapsackBlock is read_lock()-ed while the pending
  * Modification are applied to the copy of the instance, unless the
  * identity of the Solver owns it already [see Block::is_owned_by()], and
  * given back before the solve: kBlockLocked is returned if it cannot be. */

 int compute( bool changedvars = true ) override;

/*--------------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/

 /// a lower bound on the optimum
 /** For a maximization, the value of the current solution [see
  * new_var_solution()]; for a minimization, that of the solution of the
  * run less the error it may have made [see intUseCutOff and
  * intEpsDomination], or the cutoff it has proven. */

 OFValue get_lb( void ) override {
  return( f_sense ? cur_value() : - ( f_obj + f_ub_extra ) );
  }

 /// an upper bound on the optimum, as get_lb() with the senses swapped

 OFValue get_ub( void ) override {
  return( f_sense ? f_obj + f_ub_extra : - cur_value() );
  }

 /// return the value of the (current) solution, in the Block's own sense

 OFValue get_var_value( void ) override {
  return( f_sense ? cur_value() : - cur_value() );
  }

 /// write the current solution into the variables of the BinaryKnapsackBlock

 void get_var_solution( Configuration * solc = nullptr ) override;

 /// how much of the previous solve the last one reused [see intReopt]
 /** Returns 0 if the last compute() solved the instance from scratch, 1 if
  * it started from the previous solution as the incumbent, 2 if it
  * returned the previous solution with no solve because the changes could
  * not have made it suboptimal, 3 if it did so because a Lagrangian bound
  * showed it, and 4 if it needed the Martello-Toth bound for some item. */

 [[nodiscard]] int get_reopt_outcome( void ) const { return( f_outcome ); }

/*--------------------------------------------------------------------------*/
/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*---------------------------- PROTECTED TYPES -----------------------------*/
/*--------------------------------------------------------------------------*/

 /// a non-dominated DP state: profit/weight sum plus backtrack info

 struct State {
  long   wsum;       ///< weight sum of the state ( <= residual capacity )
  double psum;       ///< profit sum of the state
  int    parent;     ///< index of the originating state in the previous step
  bool   took;       ///< whether the current item was added to reach this
		     ///< state
  };

/*--------------------------------------------------------------------------*/
/*--------------------------- PROTECTED METHODS ----------------------------*/
/*--------------------------------------------------------------------------*/

 /// build the integer-weight cores from the base's normalized instance:
 /// checks the weight integrality, floors the residual capacity into f_C and
 /// pre-fixes the integer items that cannot fit it

 void extract_instance( void );

 /// solve the core and set f_obj / f_x, dispatching to the fast break-item
 /// enumeration (no continuous variables) or to the Pareto-frontier +
 /// fractional-fill scheme (with continuous variables)

 void enumerate_states( void );

 /// break-item core enumeration of the pure 0-1 integer knapsack.
 /** Solves \f$ \max \sum_i p_i x_i \f$ s.t. \f$ \sum_i w_i x_i \le C \f$,
  * \f$ x_i\in\{0,1\} \f$. With the items in non-increasing efficiency order
  * \f$ \tfrac{p_1}{w_1}\ge\tfrac{p_2}{w_2}\ge\dots \f$, the break item
  * \f$ b \f$ is the first with
  * \f$ \sum_{i<b} w_i \le C < \sum_{i\le b} w_i \f$; the break
  * solution takes \f$ x_i=1,\,i<b \f$ (profit \f$ \hat p=\sum_{i<b}p_i \f$,
  * weight \f$ \hat w=\sum_{i<b}w_i \f$, residual \f$ r=C-\hat w \f$). Only the
  * deviations from it are enumerated; a state \f$ s=(s_p,s_w) \f$ is pruned
  * when its LP bound cannot beat the incumbent \f$ z \f$:
  * \f[ B(s)=\begin{cases}
  *   s_p+(C-s_w)\,\dfrac{p_{nr}}{w_{nr}}, & s_w\le C\\[2.2ex]
  *   s_p-(s_w-C)\,\dfrac{p_{nl}}{w_{nl}}, & s_w> C
  *   \end{cases}\qquad\text{prune if } B(s)<z+1, \f]
  * where \f$ nr \f$ / \f$ nl \f$ are the next unprocessed right / left items.
  * Returns the optimal core profit and fills @p in with the chosen items.
  * Virtual so that a derived Solver can bring its own engine for the integer
  * core while keeping all the rest (see RECORDBinaryKnapsackSolver). */

 virtual double solve_integer_core( std::vector< char > & in );

 /// trivial divisibility bound: effective (reduced) capacity.
 /** With \f$ g=\gcd_i w_i \f$ every reachable weight is a multiple of
  * \f$ g \f$, so the usable capacity is
  * \f[ \bar C=\Big\lfloor\tfrac{C}{g}\Big\rfloor\,g\le C. \f]
  * Returned in place of @p C: it is exact for feasibility (all state
  * weights are multiples of \f$ g \f$) and only tightens the bounds; it
  * applies to the pure-integer core, the continuous fill keeps the real
  * \f$ C \f$. */

 long divisibility_capacity( const std::vector< long > & w , int m ,
                             long C ) const;

 /// strong initial heuristic: a good feasible incumbent to seed the pruning.
 /** Returns the best of three O(n) feasible extensions of the break solution
  * \f$ \hat x \f$ (so always \f$ \ge\hat p \f$):
  * \f[ z_{H1}=\hat p+\max\Big\{\textstyle\sum_{i\in F}p_i :
  *     F\subseteq\{b,\dots\}\text{ greedily filled, }
  *     \hat w+\textstyle\sum_{i\in F}w_i\le C\Big\}, \f]
  * \f[ z_{H2}=\hat p-p_{b-1}+\textstyle\sum_{i\in F'}p_i
  *     \quad\text{(drop the least efficient taken item, refill)} , \f]
  * \f[ z_{H3}=\hat p-\textstyle\sum_{i\in D}p_i+p_b
  *     +\textstyle\sum_{i\in F''}p_i
  *     \quad\text{(drop left items until } b \text{ fits, refill)} , \f]
  * with \f$ F',F'' \f$ the greedy refills of the respective residuals. Inputs
  * are in efficiency-sorted core order; @p C is the effective capacity, @p in
  * receives the achieving selection. */

 double initial_heuristic( const std::vector< long > & w ,
                           const std::vector< double > & p , int m , int b ,
                           long wsumb , double psumb , long C ,
                           std::vector< char > & in );

 /// Martello-Toth U2 global upper bound (the break item is wholly in or out).
 /** \f[ U^{2}=\max\Big\{\;
  *   \hat p+\big\lfloor r\,\tfrac{p_{b+1}}{w_{b+1}}\big\rfloor ,
  *   \;\; \hat p+p_b-\big\lceil (w_b-r)\,\tfrac{p_{b-1}}{w_{b-1}}\big\rceil
  *   \;\Big\} , \f]
  * with \f$ \hat p \f$, \f$ r=C-\hat w \f$ as above (the floor/ceil are
  * dropped for non-integer profits). Provably
  * \f$ U^{2}\le U^{D}=\hat p+r\,p_b/w_b \f$ (the Dantzig bound), hence always
  * valid. @p C is the effective capacity. */

 double upper_bound_u2( const std::vector< long > & w ,
                        const std::vector< double > & p , int m , int b ,
                        long wsumb , double psumb , long C , bool intp ) const;

 /// surrogate relaxation with a cardinality constraint (COMBO scheme).
 /** Let \f$ N_{\max} \f$ be the largest cardinality that fits \f$ C \f$ (the
  * \f$ N_{\max} \f$ smallest weights sum to \f$ \le C \f$) and
  * \f$ N_{\min} \f$ the smallest cardinality whose largest profits exceed
  * \f$ z \f$. When one of them is within 1 of the break cardinality \f$ b \f$
  * (the cardinality is then essentially forced) the capacity and cardinality
  * constraints are aggregated with a multiplier \f$ \mu \f$ into the single
  * surrogate constraint
  * \f[ \sum_i (w_i+\mu)\,x_i\ \le\ C+\mu\,k, \f]
  * and the surrogate upper bound is \f$ \min_{\mu} U^{SF}(\mu) \f$ with
  * \f$ U^{SF}(\mu) \f$ the fractional-knapsack value of the items
  * \f$ (p_i,\,w_i+\mu) \f$ under capacity \f$ C+\mu k \f$. A dichotomy at
  * \f$ b \f$ (\f$ \sum_i x_i\le b \f$ vs \f$ \ge b+1 \f$) is a complete,
  * always valid case split. Returns \f$ +\infty \f$ (no tightening) for a wide
  * window. */

 double surrogate_bound( const std::vector< long > & w ,
                         const std::vector< double > & p , int m , int b ,
                         long C , double z ) const;

 /// tightest surrogate fractional bound for a fixed cardinality @p card.
 /** \f[ \min_{\,\mathrm{slo}\le\mu\le\mathrm{shi}}\; U^{SF}(\mu),\qquad
  *   U^{SF}(\mu)=\text{fractional knapsack of }(p_i,w_i+\mu)
  *   \text{ under }C+\mu\,\mathrm{card}. \f]
  * Any \f$ \mu \f$ gives a valid bound, so the minimum does too; the minimiser
  * is located by a gradient binary search over the integer multiplier; the
  * minimising \f$ \mu \f$ is returned through @p out_sur when not null. */

 double surrogate_card_bound( const std::vector< long > & w ,
                              const std::vector< double > & p , int m ,
                              int card , long C , long slo , long shi ,
                              long * out_sur = nullptr ) const;

 /// surrogate relaxation with cardinality constraints, solved exactly.
 /** Like surrogate_bound() splits on the forced cardinalities, but each case
  * \f$ k \f$ (with its minimising multiplier \f$ \mu \f$) is improved from the
  * fractional bound to the EXACT optimum of the surrogate subproblem
  * \f[ z^{S}=\max\Big\{\sum_i p_i x_i :\ \sum_i (w_i+\mu)\,x_i \le C+\mu k ,
  *     \ x_i\in\{0,1\}\Big\} \ \ge\ \max\{\,p(x): x\text{ feasible, } |x|
  *     \text{ in the case}\,\} , \f]
  * which being a relaxation is itself a valid - usually certifying - upper
  * bound (the fractional bound is kept when the exact solve is truncated).
  * Moreover, if the optimum \f$ x^\* \f$ has \f$ \sum_i x_i^\*=k \f$ then
  * \f$ \sum_i w_i x_i^\* = \sum_i (w_i+\mu)x_i^\* - \mu k \le C \f$: it is
  * feasible for the original problem and, when \f$ \sum_i p_i x_i^\* > z \f$,
  * raises the incumbent (@p z and @p best_in , sorted-core order). Returns
  * the combined ceiling over the case split, \f$ +\infty \f$ when no
  * cardinality is forced. */

 double surrogate_solve( const std::vector< long > & w ,
                         const std::vector< double > & p , int m , int b ,
                         long C , double & z , std::vector< char > & best_in );

 /// the break-item core enumeration over an explicit instance.
 /** The engine behind solve_integer_core(), reusable on any positive-weight
  * positive-profit 0-1 instance \f$ ( w , p , C ) \f$ — in particular on the
  * surrogate subproblems, which surrogate_solve() solves by recursing here
  * with @p relx set (no surrogate relaxation inside a surrogate solve). The
  * caller's incumbent @p lb floors the bound pruning, making the search only
  * ever work towards a strict improvement: the return is the exact optimum
  * (and @p in the achieving selection, in the items' input order) when it is
  * \f$ >lb \f$, and \f$ -\infty \f$ — a proof that no solution beats @p lb —
  * otherwise. Pass \f$ -\infty \f$ to always obtain the optimum.
  *
  * Identical items are aggregated into one item with a multiplicity
  * \f$ d_i \f$, and an item that exactly doubles another is folded into it
  * (multiplicity reduction):
  * \f[ ( p_{i'} , w_{i'} ) = ( 2 p_i , 2 w_i ) \ \Longrightarrow\
  *     d_i \leftarrow d_i + 2\,d_{i'} , \f]
  * applied transitively in decreasing weight order (chains
  * \f$ 8w \to 4w \to 2w \f$ unwind onto the base item), every solution of the
  * reduced instance mapping back to one of equal value. The \f$ d_i \f$
  * copies are then expanded in binary-decomposed batches
  * \f$ 1 , 2 , 4 , \dots \f$ — so any count in \f$ [ 0 , d_i ] \f$ is
  * reachable in \f$ O( \log d_i ) \f$ merges — and as soon as one batch
  * yields no new non-dominated state the item is closed, since every later
  * translate of the frontier is then a translate of an already-merged one. */

 double core_enumerate( const std::vector< long > & iw ,
                        const std::vector< double > & ip , long C ,
                        std::vector< char > & in , double lb , bool relx );

 /// the core enumeration on the whole of the given instance
 /** The engine behind core_enumerate() (same arguments and result), which
  * calls it either on the whole instance or, with intLazyCore > 0, on a
  * fixed core around the break item (see set_par()). */

 double core_enumerate_full( const std::vector< long > & iw ,
                             const std::vector< double > & ip , long C ,
                             std::vector< char > & in , double lb ,
                             bool relx );

 /// the engine of core_enumerate_full(), with state profits of type PT
 /** core_enumerate_full() calls it with PT = long when all the profits are
  * integers (and their sum is exactly representable as a double), so that
  * the per-state arithmetic of the enumeration is integer, with PT = double
  * otherwise; with EXT the error, the solution cutoff and the pool of
  * intMaxSol are handled, which costs nothing to the engine without. */

 template< class PT , bool EXT >
 double core_enumerate_engine( const std::vector< long > & iw ,
                               const std::vector< double > & ip , long C ,
                               std::vector< char > & in , double lb ,
                               bool relx );

 /// combine the integer Pareto frontier with the fractional fill of the
 /// continuous variables; returns the optimal core profit, fills @p in (over
 /// the integer core items) and @p cx (over the continuous core items)

 double solve_with_continuous( std::vector< char > & in ,
                               std::vector< double > & cx );

/*--------------------------------------------------------------------------*/
/*---------------------------- PROTECTED FIELDS ----------------------------*/
/*--------------------------------------------------------------------------*/

 /* the integer-weight view of the base's normalized core - - - - - - - - - */

 long   f_C;                      ///< integer residual capacity = floor(f_Cd)

 /* integer core: free 0-1 items, weights/profits normalised to be positive;
  * "complement" items (originally negative weight and profit) are stored with
  * flipped sign and v_comp = 1, so that x_orig = 1 - ( chosen in the core ) */

 std::vector< long >   v_w;       ///< weights of the integer core
				  ///< items ( > 0 )
 std::vector< double > v_p;       ///< profits of the integer core
				  ///< items ( > 0 )
 std::vector< Index >  v_orig;    ///< original item index of each core item
 std::vector< char >   v_comp;    ///< 1 if the item is complemented

 /* continuous core: free continuous items, same positive normalisation and
  * complement convention as the integer core */

 std::vector< long >   v_cw;      ///< weights of the continuous core items
 std::vector< double > v_cp;      ///< profits of the continuous core items
 std::vector< Index >  v_corig;   ///< original item index of each cont. item
 std::vector< char >   v_ccomp;   ///< 1 if the continuous item is complemented

 /* solution - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 double f_obj;                    ///< optimal value (maximisation sense)

 /* reoptimization - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 int f_reopt;                     ///< the intReopt parameter
 int f_surrogate;                 ///< the intSurrogate parameter
 int f_surr_trigger;              ///< the intSurrTrigger parameter
 int f_surr_adapt;                ///< the intSurrAdapt parameter
 long f_rec_left;                 ///< states left to the surrogate recursion
                                  ///< (set before each surrogate solve)
 long f_state_cap;                ///< if >= 0, core_enumerate_full() stops
                                  ///< past this many states and returns the
                                  ///< best solution found (a heuristic)
 int f_dp_ext;                    ///< the intDPExtension parameter
 int f_dom_fix;                   ///< the intDominanceFix parameter
 int f_red_fix;                   ///< the intReductionFix parameter
 int f_heur;                      ///< the intPrimalHeur parameter
 int f_lazy_core;                 ///< the intLazyCore parameter
 int f_use_cut;                   ///< the intUseCutOff parameter
 int f_eps_dom;                   ///< the intEpsDomination parameter

 double f_dom_eps = 0;            ///< dblDomEps
 double f_dom_acc = 0;            ///< dblDomAcc
 double f_rel_acc = 1e-6;         ///< dblRelAcc [see dblDomAcc]
 double f_abs_acc = Inf< double >();   ///< dblAbsAcc [see dblDomAcc]
 double f_up_cut = Inf< double >();    ///< dblUpCutOff
 double f_lw_cut = - Inf< double >();  ///< dblLwCutOff

 /* what a solve may stop at and the error it may make, in the frame of the
  * call of core_enumerate_engine() under way: set by solve_integer_core()
  * and core_enumerate() around the calls they make - - - - - - - - - - - */

 double f_eps_cut = 0;            ///< the widening of the cuts
 double f_eps_sig = 0;            ///< the error the eps-dominance may make
                                  ///< over all the merges [see
                                  ///< intEpsDomination]
 double f_slack = 0;              ///< the error the eps-dominance has made
 double f_cutmax = - Inf< double >();  ///< the largest bound cut only by
                                  ///< the widening, in the frame of
                                  ///< solve_integer_core()
 double f_frame_off = 0;          ///< the profit fixed outside the call
                                  ///< under way, which takes its bounds
                                  ///< to that frame
 double f_sol_cut = Inf< double >();  ///< the value that stops the
                                  ///< enumeration [see intUseCutOff]
 bool f_cut_hit = false;          ///< if the enumeration stopped there
 bool f_collect = false;          ///< if the packings met are collected
 std::vector< std::vector< char > > v_cand;  ///< the packings met

 /* the outcome of the last compute() - - - - - - - - - - - - - - - - - - - */

 int f_status = kOK;              ///< what it returned
 double f_ub_extra = 0;           ///< the upper bound (maximization sense)
                                  ///< less f_obj
 double f_cut_floor = - Inf< double >();  ///< the bound cutoff proven, in
                                  ///< the core, - Inf if none
 double f_gap = 0;                ///< the error the solve may have made

 /// the value of the current solution, maximization sense
 double cur_value( void ) const {
  return( f_pool_cur ? v_pool_val[ f_pool_cur ] : f_obj );
  }

 /// the error \f$ \varepsilon \f$ [see dblDomEps and dblDomAcc]
 double dom_eps( void ) const {
  if( f_dom_acc <= 0 )
   return( f_dom_eps );
  // a lower bound on | v |, v the optimum: f_base plus the greedy packing
  // and plus the Dantzig bound bracket it
  std::vector< char > gin;
  double ub;
  const double lo = f_base + greedy_packing( gin , ub );
  const double up = f_base + ub;
  const double va = ( lo >= 0 ) ? lo : ( ( up <= 0 ) ? - up : 0 );
  double acc = std::max( f_rel_acc , 0.0 ) * std::max( va , 1.0 );
  if( std::isfinite( f_abs_acc ) )
   acc = std::max( acc , f_abs_acc );
  return( std::max( f_dom_eps , f_dom_acc * acc ) );
  }

 /// the bound cutoff in the core, - Inf if none [see intUseCutOff]
 double cut_floor( void ) const {
  const double c = f_sense ? f_lw_cut : - f_up_cut;
  return( ( ( f_use_cut & 1 ) && ( c > - Inf< double >() ) )
          ? c - f_base : - Inf< double >() );
  }

 /// the solution cutoff in the core, + Inf if none [see intUseCutOff]
 double cut_ceiling( void ) const {
  const double c = f_sense ? f_up_cut : - f_lw_cut;
  return( ( ( f_use_cut & 2 ) && ( c < Inf< double >() ) )
          ? c - f_base : Inf< double >() );
  }

 /// the answer of a solve that has proven the bound cutoff \p L
 /** Writes in \p in the better of the previous solution \p win, of value
  * \p wlb in the core (- Inf if none), and of the greedy fill of the core
  * in order of efficiency, returns its value and records \p L [see
  * f_cut_floor]. */

 double cutoff_reached( std::vector< char > & in , std::vector< char > & win ,
                        double wlb , double L );

 /// the greedy fill of the core in order of efficiency
 /** Takes the items of the integer core by non-increasing efficiency,
  * each that fits; writes the selection in \p in, returns its value in the
  * core, and sets \p ub to the Dantzig bound of the core. */

 double greedy_packing( std::vector< char > & in , double & ub ) const;

 /// the field holding the int parameter @p par of this class

 int * int_par_ptr( idx_type par ) {
  int * const f[] = { & f_reopt , & f_surrogate , & f_surr_trigger ,
                      & f_surr_adapt , & f_dp_ext , & f_dom_fix ,
                      & f_red_fix , & f_heur , & f_lazy_core ,
                      & f_use_cut , & f_eps_dom };
  return( f[ par - intReopt ] );
  }

 /// the names of the int parameters of this class, in enum order

 static const std::vector< std::string > & par_names( void ) {
  static const std::vector< std::string > n = { "intReopt" , "intSurrogate" ,
   "intSurrTrigger" , "intSurrAdapt" , "intDPExtension" ,
   "intDominanceFix" , "intReductionFix" , "intPrimalHeur" , "intLazyCore" ,
   "intUseCutOff" , "intEpsDomination" };
  return( n );
  }
 bool f_prev_valid;               ///< v_prev_x holds the last optimal solution
 std::vector< double > v_prev_x;  ///< last optimal solution (original items)

 /// the previous solution repaired to the current data, as a core incumbent
 /** Repairs v_prev_x to the current mirror (see intReopt) and, if the result
  * is a 0-1 feasible solution, writes in @p in its core image and returns its
  * value in the core (i.e., net of f_base); returns -Inf otherwise. */

 double warm_incumbent( std::vector< char > & in ) const;

 /// the core of the last solve and its optimal solution (intReopt 2)

 long f_last_C = -1;
 std::vector< long > v_last_w;
 std::vector< double > v_last_p;
 std::vector< Index > v_last_orig;
 std::vector< char > v_last_comp;
 std::vector< char > v_last_in;

 /// if the last core solution is still optimal for the current core (see
 /// intReopt 2 and 3), write it in @p in and return its value, else return
 /// -Inf

 double last_still_optimal( std::vector< char > & in ) const;

 /// whether the bounds clear the suspect items of the core [see intReopt]
 /** For each suspect item k of the core (index into v_w), the Lagrangian
  * bound of the core with x_k = 1 - y[ k ] (and, with intReopt >= 4, the
  * Martello-Toth one where it fails) is compared with the value z of the
  * core solution y: returns 1 if none can beat it, 0 if some can, and -1 if
  * the bounds do not apply (some negative profit in the core); by_mt is set
  * if the Martello-Toth bound was needed. */

 int clear_suspects( const std::vector< std::size_t > & sus ,
		     const std::vector< char > & y , double z ,
		     bool & by_mt ) const;

 /// the certificate of intReopt 5, on the original items
 /** As last_still_optimal(), but the conditions are checked on the
  * original items [see intReopt], so that the core may differ from the one
  * of the last solve; returns the core value of the last solution, written
  * in \p in, if it is still optimal, and - Inf otherwise. */

 double still_optimal_by_items( std::vector< char > & in ) const;

 /// the data and the solution of the last solve on the original items, the
 /// profits in the maximization sense, that intReopt 5 checks

 std::vector< double > v_last_P;
 std::vector< double > v_last_W;
 std::vector< unsigned char > v_last_fxd;
 double f_last_Cap = 0;
 std::vector< double > v_last_x;

 /// the multiplier of the Lagrangian bound of last_still_optimal(), < 0 if
 /// it is to be recomputed

 mutable double f_lambda = -1;

 /// the consecutive failures of the bound test of last_still_optimal(), and
 /// the calls still to skip before trying it again

 mutable int f_cert_fail = 0;
 mutable int f_cert_wait = 0;

 /// what get_reopt_outcome() returns

 mutable int f_outcome = 0;

/*--------------------------------------------------------------------------*/
/*----------------------- PRIVATE PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 private:

 SMSpp_insert_in_factory_h;  // insert CoreDPBinaryKnapsackSolver in the
			     // factory

 };  // end( class( CoreDPBinaryKnapsackSolver ) )

/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* CoreDPBinaryKnapsackSolver.h included */

/*--------------------------------------------------------------------------*/
/*------------------ End File CoreDPBinaryKnapsackSolver.h -----------------*/
/*--------------------------------------------------------------------------*/
