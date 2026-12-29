/*--------------------------------------------------------------------------*/
/*----------------------- File BinaryKnapsackBlock.h -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the *concrete* class BinaryKnapsackBlock, which
 * implements the Block concept [see Block.h] for a Knapsack problem with
 * linear objective and both integer and continuous variables.
 *
 * \author Francesca Demelas \n
 *         Laboratoire d'Informatique de Paris Nord \n
 *         Universite' Sorbonne Paris Nord \n
 *
 * \author Federica Di Pasquale \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Francesca Demelas, Federica Di Pasquale,
 *                      Antonio Frangioni
 */
/*--------------------------------------------------------------------------*/
/*---------------------------- DEFINITIONS ---------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __BinaryKnapsackBlock
 #define __BinaryKnapsackBlock 
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "Block.h"

#include "Change.h"

#include "FRowConstraint.h"

#include "FRealObjective.h"

#include "LinearFunction.h"

#include "Solution.h"

#include <algorithm>

#include <cstdint>

#include <list>

#include <set>

#include <tuple>

#include <unordered_map>

#include <unordered_set>

/*--------------------------------------------------------------------------*/
/*------------------------------ NAMESPACE ---------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{
 class BinaryKnapsackSolution;//forward declaration of BinaryKnapsacKSolution

/*--------------------------------------------------------------------------*/
/*------------------------------ CLASSES -----------------------------------*/
/*--------------------------------------------------------------------------*/
/*---------------------- CLASS BinaryKnapsackBlock -------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// implementation of the Block concept for the Binary Knapsack problem
/** The BinaryKnapsackBlock class implements the Block concept [see Block.h]
 * for the Binary Knapsack problem.
 *
 * The data of the problem consist of two vectors W and P of the same size 
 * n = |W| = |P|, where n is the number of items. W[ i ] is the weight of
 * item i and P[ i ] is the profit of item i. Finally C is the total capacity
 * of the Knapsack.
 *
 * A formulation of the problem is:
 * \f[
 *  \max \sum_{ i = 1 }^{ n } P[ i ] X[ i ]
 * \f]
 * \f[
 *  \sum_{ i = 1 }^{ n } W[ i ] X[ i ] \leq C      (1)
 * \f]
 * \f[
 *   X[ i ] \in \{ 0 , 1 \} \quad i = 1, \dots, n  (2)
 * \f]
 * 
 * By default it is a maximization problem, but it is possible to change the 
 * sense of the objective with the method set_objective_sense() that changes 
 * the value of f_sense.
 *
 *   - f_sense = true for a maximization problem
 *
 *   - f_sense = false for a minimization problem
 * 
 * The set of items is assumed not to be changed (save for changing weights and
 * profits, and for items to be fixed or unfixed).
 *
 * Besides (1)-(2), the abstract representation can be the arc-flow
 * formulation of the dynamic programming recursion of the problem, chosen
 * by the BlockConfig [see generate_abstract_constraints()]. Each item i
 * being complemented if W[ i ] < 0, the weights are W'[ i ] = | W[ i ] |
 * and the capacity is C' = \lfloor C \rfloor - \sum_{ i : W[ i ] < 0 }
 * W[ i ]; a node ( i , s ) is the state of the recursion after the first i
 * items with s \leq C' the weight used, and each node ( i , s ) with
 * i < n has at most two arcs, the one setting X[ i ] = 0 and the one
 * setting X[ i ] = 1, to ( i + 1 , s ) and ( i + 1 , s + W'[ i ] ) (which
 * one goes where depends on the sign of W[ i ]). With \theta_a the flow on
 * the arc a, the formulation is
 * \f[
 *  \sum_{ a \in \delta^+( 0 , 0 ) } \theta_a = 1 \;,\quad
 *  \sum_{ a \in \delta^-( v ) } \theta_a =
 *  \sum_{ a \in \delta^+( v ) } \theta_a \quad
 *  v = ( i , s ) \,,\; 0 < i < n
 * \f]
 * \f[
 *  X[ i ] = \sum_{ a \in A^1_i } \theta_a \quad i = 1, \dots, n \;,\quad
 *  \theta \geq 0
 * \f]
 * where A^1_i is the set of the arcs setting X[ i ] = 1, plus (1). It needs
 * every item to be binary and the weights to be integer, and it describes
 * the convex hull of the solutions, so that its continuous relaxation is
 * exact: the Block can then be the "easy" component of a decomposition
 * method, whose master problem holds its whole formulation. Since the graph
 * has up to ( n + 1 ) ( C' + 1 ) nodes, the formulation can also be
 * restricted to a subset of the arcs, those of the solutions seen so far:
 * the solutions it describes are then those of the paths in the arcs that
 * it has, which are solutions of the problem, and generate_dynamic_variables()
 * adds the arcs of the path of the current value of the X. This is the
 * restricted structured master of the structured Dantzig-Wolfe
 * decomposition (cf. A. Frangioni, B. Gendron "A Stabilized Structured
 * Dantzig-Wolfe Decomposition Method" Mathematical Programming 140(1),
 * 45-76, 2013). With the arc-flow formulation the weights, the capacity and
 * the integrality of the items cannot be changed. */

class BinaryKnapsackBlock : public Block {

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Public types
 *  @{ */

 using boolVec = std::vector< bool >;
 using c_boolVec = const boolVec;
 using boolVec_it = boolVec::iterator;
 using c_boolVec_it = boolVec::const_iterator;

 using doubleVec = std::vector< double >;
 using c_doubleVec = const doubleVec ;
 using dblVec_it = doubleVec::iterator;
 using c_dblVec_it = doubleVec::const_iterator;

/** @} ---------------------------------------------------------------------*/
/*------------------------------- FRIENDS ----------------------------------*/
/*--------------------------------------------------------------------------*/

 friend BinaryKnapsackSolution;  ///< make BinaryKnapsackSolution friend

/*--------------------------------------------------------------------------*/
/*--------------------- PUBLIC METHODS OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Constructor and Destructor
 *  @{ */

 /// constructor of BinaryKnapsackBlock, taking a pointer to the father Block
 /** Constructor of BinaryKnapsackBlock. It accepts a pointer to the father 
  * Block, which can be of any type, defaulting to nullpt so that this can 
  * also be used as the void constructor. */

 explicit BinaryKnapsackBlock( Block * father = nullptr )
  : Block( father ) , f_C( 0 ) , AR( 0 ) , f_sense( true ) , 
    f_cond_lower( - Inf< double >() ) , f_cond_upper( + Inf< double >() ) {}

/*--------------------------------------------------------------------------*/
 /// destructor of BinaryKnapsackBlock: deletes the abstract representation

 virtual ~BinaryKnapsackBlock() { guts_of_destructor(); }

/**@} ----------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Other initializations
 *  @{ */

 using Block::load;  // restore the hidden overloaded methods

 /// loads the Binary Knapsack instance from memory, copying
 /** Loads the Binary Knapsack instance from memory, copying the data from
  * the input parameters. The parameters are:
  *
  * - n         is the number of items   
  *
  * - Capacity  is the capacity of the Knapsack
  *
  * - Weights   is the vector of weights, which must have size equal to n
  *
  * - Profits   is the vector of profits, which must have size equal to n
  *
  * - Integrality is the vector of the integrality of the items, true for an
  *             item that can only be taken as a whole and false for one
  *             whose variable is continuous in [ 0 , 1 ]; it must either
  *             have size equal to n or be empty, in the latter case all the
  *             items are integer
  *
  * - fxd       is the vector saying how the items are fixed, 0 for not
  *             fixed, 1 for fixed to 0 and 2 for fixed to 1; it must either
  *             have size equal to n or be empty, in the latter case no item
  *             is fixed
  *
  * Like load( std::istream & ), if there is any Solver attached to this
  * BinaryKnapsackBlock then a NBModification (the "nuclear option") is 
  * issued. */

 void load( Index n , double Capacity , c_doubleVec & Weights , 
            c_doubleVec & Profits , c_boolVec & Integrality = {} ,
            const std::vector< unsigned char > fxd = {} );

/*--------------------------------------------------------------------------*/
 /// loads the Binary Knapsack instance from memory, moving
 /** Loads the Binary Knapsack instance from memory, moving the data from
  * the input parameters. The parameters are:
  *
  * - n         is the number of items   
  *
  * - Capacity  is the capacity of the Knapsack
  *
  * - Weights   is the vector of weights, which must have size equal to n
  *
  * - Profits   is the vector of profits, which must have size equal to n
  *
  * - Integrality is the vector of the integrality of the items, true for an
  *             item that can only be taken as a whole and false for one
  *             whose variable is continuous in [ 0 , 1 ]; it must either
  *             have size equal to n or be empty, in the latter case all the
  *             items are integer
  *
  * - fxd       is the vector saying how the items are fixed, 0 for not
  *             fixed, 1 for fixed to 0 and 2 for fixed to 1; it must either
  *             have size equal to n or be empty, in the latter case no item
  *             is fixed
  *
  * Like load( std::istream & ), if there is any Solver attached to this
  * BinaryKnapsackBlock then a NBModification (the "nuclear option") is 
  * issued. */

 void load( Index n , double Capacity , doubleVec && Weights , 
            doubleVec && Profits , boolVec && Integrality = {} ,
            std::vector< unsigned char > && fxd = {} );

/*--------------------------------------------------------------------------*/
 /// load instance from txt file
 /** Loads a BinaryKnapsackBlock out of std::istream, with each element being
  * separated by whitespaces and possibly comments. Two input formats are
  * supported, selected by \p frmt:
  *
  * - frmt == 0 [default]: the native format
  *
  *   - number of items
  *   - capacity of the knapsack
  *   - for i = 1 to n: weight of item i
  *   - for i = 1 to n: profit of item i
  *
  *   If the stream (after having extracted whitespaces and comments) does
  *   not eof() here, then
  *
  *   - for i = 1 to n: integrality of item i (true if integral, false if not)
  *
  *   If integrality is not specified, true is assumed for all objects.
  *
  * - frmt == 'P': the Pisinger/Jooken knapsack benchmark format
  *
  *   - number of items
  *   - for i = 1 to n: "<index> <profit> <weight>" (one item per line)
  *   - capacity of the knapsack
  *
  *   the index column is ignored and all items are assumed integral.
  *
  * Like load( memory ), if there is any Solver attached to this
  * BinaryKnapsackBlock then a NBModification (the "nuclear option") is
  * issued. */

 void load( std::istream & input , char frmt = 0 ) override;

/*--------------------------------------------------------------------------*/
 /// extends Block::deserialize( netCDF::NcGroup )
 /** Extends Block::deserialize( netCDF::NcGroup ) to the specific format of
  * a BinaryKnapsackBlock. Besides what is managed by serialize() method of 
  * the base Block class, the group should contains the following:
  *
  * - the dimension "NItems" containing the number of items
  *
  * - the dimension "Capacity" containing the capacity of the Knapsack
  *
  * - the variable "Weights", of type double and indexed over the dimension
  *   "NItems"; the i-th entry of the variable is assumed to contain the 
  *   weight of the i-th item;
  *
  * - the variable "Profits", of type double and indexed over the dimension
  *   "NItems"; the i-th entry of the variable is assumed to contain the
  *   profit of the i-th item;
  *
  * - the variable "Integrality", of type int and indexed over the dimension
  *   "NItems", nonzero for an item that can only be taken as a whole; if it
  *   is not there all the items are integer;
  *
  * - the attribute "Sense", of type int, zero for a minimization problem;
  *   if it is not there the problem is a maximization one, which is what a
  *   file written when the sense was not serialized describes.
  *
  * The dimensions and the variables of the data are mandatory, "Integrality"
  * and "Sense" are not. */

 void deserialize( const netCDF::NcGroup & group ) override;

/*--------------------------------------------------------------------------*/
 /// generate the abstract variables of the Binary Knapsack
 /** Method that generates the abstract Variable of the Binary Knapsack. 
  *
  * There is a binary variable for each item. An std::vector< ColVariable >
  * with exactly NItems entries is generated, the static group
  * "x_knapsack". */

 void generate_abstract_variables( Configuration * stvv = nullptr )
  override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// generate the static constraint of the Binary Knapsack.
 /** Method that generates the abstract constraint of the Binary Knapsack. 
  *
  * There is always one FRowConstraint represented as a LinearFunction whose
  * coefficients are the weights of the items. The RHS of the constraint is
  * the total capacity C of the Knapsack.
  *
  * If \p stcc, or the f_static_constraints_Configuration of the BlockConfig
  * when \p stcc is nullptr, is a SimpleConfiguration< int >, its value
  * chooses the formulation:
  *
  * - 0 (the default) is (1)-(2);
  *
  * - 1 is the arc-flow formulation with all the arcs reachable from
  *   ( 0 , 0 ), those of the items fixed only for the value they are fixed
  *   to [see the notes of the class];
  *
  * - 2 is the arc-flow formulation with only the arcs of one solution, the
  *   one with X[ i ] = 1 for the items fixed to 1 and for the unfixed items
  *   with W[ i ] < 0, and X[ i ] = 0 for the others, which uses the least
  *   weight; generate_dynamic_variables() adds the others;
  *
  * - 3 is the natural formulation (1)-(2) until generate_dynamic_variables()
  *   is first called, which turns it into 2: the rows linking the X to the
  *   arcs are there from the start, but relaxed and with no arc, so that a
  *   Solver of the Block sees (1)-(2), e.g., one computing the duals of its
  *   continuous relaxation, until the restricted arc-flow formulation is
  *   first grown, e.g., at the first evaluation of a component of a
  *   Lagrangian dual whose master problem uses it.
  *
  * With 1, 2 and 3 the X keep their type; the arc Variable are
  * a dynamic group, "BKB_arc", and the flow conservation constraints a
  * dynamic group, "BKB_flow", while the n constraints linking the X to the
  * arcs are a static group. */

 void generate_abstract_constraints( Configuration * stcc = nullptr )
  override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// adds the arcs of the current solution to a restricted arc-flow
 /** With the restricted arc-flow formulation [see
  * generate_abstract_constraints()], or with the natural one that turns
  * into it (3), which the first call turns into it, adds to it the arcs,
  * and the flow conservation constraints of their nodes, that the path of
  * the current value of the X has and the formulation has not, issuing the
  * Modification for them. A value of the X that is not a solution of the
  * problem (fractional, overweight or not respecting the fixings) adds
  * nothing, and so does any other formulation.
  *
  * If \p dyvv, or the f_dynamic_variables_Configuration of the BlockConfig
  * when \p dyvv is nullptr, is a SimpleConfiguration< int >, its value
  * chooses what is added:
  *
  * - 0 (the default) is the path of the current solution alone;
  *
  * - 1 is that path and those of the solutions that differ from the
  *   current one in the value of one unfixed item, those that are
  *   solutions: a richer restriction, whose integer solutions are more
  *   often compatible with the constraints linking the Block to others;
  *
  * - 2 is, regardless of the current value of the X, the paths of the
  *   solutions that differ in one unfixed item from any of those whose
  *   path is in the formulation, i.e., the same richer restriction built
  *   once, e.g., at the end of a solution process that has grown the
  *   formulation with 0, so that the process itself has the smaller one;
  *
  * - 3 is the path of the current solution, as with 0, and those of the
  *   solutions that differ in one unfixed item from any of the paths into
  *   which the current value of the arc Variable decomposes as a flow,
  *   e.g., those that a master problem uses in its convex combination,
  *   which are far fewer than all those in the formulation; the former
  *   grows the formulation also while the arc Variable carry no flow, as
  *   right after the natural formulation has turned into the restricted
  *   one.
  *
  * If it is instead a SimpleConfiguration< double > with value f in
  * ( 0 , 1 ], what is added, regardless of the current value of the X, is
  * the path of an optimal solution x* for the current Objective, e.g., the
  * Lagrangian one of a component of a Lagrangian dual, and for the
  * fraction f of the unfixed items with the smallest penalty, the path of
  * an optimal solution among those with that item at the value it does not
  * have in x*; the penalty is how much worse this is than x*, both being
  * found by a forward and a backward dynamic program on the arc-flow
  * graph.
  *
  * If it is a SimpleConfiguration< std::pair< double , double > > with
  * value ( f , eps ), f in [ 0 , 1 ] and eps >= 0, what is added is the
  * same as with f (none of the penalty paths if f == 0) and, for each arc
  * of the arc-flow graph whose reduced cost is at most eps, that is not in
  * the formulation and not on a path already added, the path of the best
  * solution through it. The reduced
  * cost of an arc is how much worse than x* the best solution through it
  * is, and it comes from the same two dynamic programs: these are the
  * arcs of all the eps-optimal solutions, those that the master problem
  * might need besides the one that the Solver happens to return.
  *
  * If it is a SimpleConfiguration< std::vector< double > > with value
  * ( f , eps [, g [, l ] ] ), what is added is the same as with ( f , eps ),
  * the arcs being taken by increasing reduced cost, except that with
  * g > 0 at most ceil( g * u ) paths through them are added, u being the
  * number of unfixed items, and with l != 0 they are only added once the
  * other paths bring no arc that is not in the formulation already, i.e.,
  * once the formulation has the paths of the optimal solutions and of
  * least penalty, as near the end of the solution of a Lagrangian dual. */

 void generate_dynamic_variables( Configuration * dyvv = nullptr )
  override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// generate the objective of the Binary Knapsack
 /** Method that generates the objective of the Binary Knapsack.
  *
  * The objective function is represented as a LinearFunction whose 
  * coefficients are the profits of the items. The sense of the objective is
  * maximization if f_sense == true or minimization if f_sense == false. */

 void generate_objective( Configuration * objc = nullptr ) override;

/** @} ---------------------------------------------------------------------*/
/*--------- Methods for reading the data of the BinaryKnapsackBlock --------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for reading the data of the BinaryKnapsackBlock
 *  @{ */

 /// getting the current sense of the Objective

 int get_objective_sense( void ) const override final { 
  return( f_sense ? Objective::eMax : Objective::eMin );
  }

/*--------------------------------------------------------------------------*/
 /// getting a valid upper bound on the value of the Objective
 /** In order to compute a valid upper bound, first note:
  * 
  * If it is a maximization problem, then 
  *
  * - all the items i with negative weight W[ i ] < 0 and positive profit 
  *   P[ i ] > 0 are contained in the optimal solution.
  * 
  * - all the items i with positive weight W[ i ] > 0 and negative profit 
  *   P[ i ] < 0 are not contained in the optimal solution.
  *
  * Similarly if it is a minimization problem changing the sign of the profits
  *
  * Once all these items have been preprocessed, a valid upper bound on the 
  * optimal value of the problem is computed as a sum of the positive profits 
  * of all the remaining items (plus the sum of the profits of the selected 
  * preprocessed items).
  *
  * If the objective sense is maximization this is also a global valid upper
  * bound, otherwise it is a conditionally valid upper bound, because the 
  * problem could be empty (and it being a minimization one this would mean 
  * that its optimal value is + infinity) */

 double get_valid_upper_bound( bool conditional = false ) 
  override final {
  if( ! f_sense  )  // if the sense is minimization
   if( ( ! conditional ) && is_empty() )
    return( Inf< double >() );

  if( std::isinf( f_cond_upper ) )
   compute_conditional_bounds();

  return( f_cond_upper );
  }

/*--------------------------------------------------------------------------*/
 /// getting a lower bound on the value of the Objective
 /** In order to compute a lower bound, first note:
  * 
  * If it is a maximization problem, then 
  *
  * - all the items i with negative weight W[ i ] < 0 and positive profit 
  *   P[ i ] > 0 are contained in the optimal solution.
  * 
  * - all the items i with positive weight W[ i ] > 0 and negative profit 
  *   P[ i ] < 0 are not contained in the optimal solution.
  *
  * Similarly if it is a minimization problem changing the sign of the profits
  *
  * Once all these items have been preprocessed, a lower bound on the optimal
  * value of the problem is computed as a sum of the negative profits of all 
  * the remaining items (plus the sum of the profits of the selected 
  * preprocessed items). 
  *
  * If the objective sense is minimization this is also a global valid lower
  * bound, otherwise it is a conditionally valid lower bound, because the 
  * problem may be empty (and it being a maximization one this would mean that
  * its optimal value is - infinity). */

 double get_valid_lower_bound( bool conditional = false ) 
  override final {
  if( f_sense )  // if the sense is maximization
  if( ( ! conditional ) && is_empty() )
   return( -Inf< double >() );

  if( std::isinf( f_cond_lower ) )
   compute_conditional_bounds();

  return( f_cond_lower );
  }

/*--------------------------------------------------------------------------*/
 /// the penalties of fixing each free binary item, by dynamic programming
 /** Implements Block::get_fixing_penalties() by one forward and one
  * backward dynamic programming over the free items, with the current
  * profits (which a LagBFunction keeps at the Lagrangian costs) and the
  * current fixings, those of fix_x() as well as those of the ColVariable:
  * an item of negative weight is complemented, as one fixed is taken out of
  * the capacity. It returns false, leaving \p pen untouched, if the
  * Variable have not been generated, if some item is continuous, if the
  * weights and the capacity of the free items are not integer, or if the
  * table, of the number of free items times the capacity, has more than
  * 10^8 entries. */

 bool get_fixing_penalties(
  std::vector< std::tuple< ColVariable * , double , double > > & pen )
  override;

/*--------------------------------------------------------------------------*/
 /// get the number of items

 Index get_NItems( void ) const { return( v_P.size() ); }

/*--------------------------------------------------------------------------*/
 /// get the capacity of the Knapsack

 double get_Capacity( void ) const { return( f_C ); }

/*--------------------------------------------------------------------------*/
 /// get the number of continuous variables

 Index get_N_Cont_Items( void ) const { return( countCont ); }

/*--------------------------------------------------------------------------*/
 /// given an index i return the weight of item i 

 double get_Weight( Index i ) const { 
  if( i >= get_NItems() )
   throw( std::invalid_argument( "BinaryKnapsackBlock::get_Weight: "
                                 "invalid item" ) );
  return( v_W[ i ] ); 
  }

/*--------------------------------------------------------------------------*/
 /// given a range rng return the vector of weigths of items in that range

 void get_Weights( dblVec_it weights, Range rng ) const { 
  
  if( rng.second >= get_NItems() )
   throw( std::invalid_argument( "BinaryKnapsackBlock::get_Weights: "
                                 "range not valid" ) );

  for( Index i = rng.first; i < rng.second ; ++i )
   *(weights++) = v_W[ i ];
  }

/*--------------------------------------------------------------------------*/
 /// given a Subset of items nms return the vector of their weigths 

 void get_Weights( dblVec_it weights , Subset && nms ) const { 
  
  for( Index i : nms ) {
   if( i >= get_NItems() )
    throw( std::invalid_argument( "BinaryKnapsackBlock::get_Weights: "
                                  "invalid index in nms" ) );
   *(weights++) = v_W[ i ];
   }
  }

/*--------------------------------------------------------------------------*/
 /// get the vector of Weights

 c_doubleVec & get_Weights( void ) const { return( v_W ); }

/*--------------------------------------------------------------------------*/
 /// given an index i return the integrality of item i 

 bool get_Integrality( Index i ) const { 
  if( i >= get_NItems() )
   throw( std::invalid_argument( "BinaryKnapsackBlock::get_Integrality: "
                                 "invalid item" ) );
  return( v_I[ i ] );
  }

/*--------------------------------------------------------------------------*/
 /// given a range rng return the integrality vector of items in that range

 void get_Integrality( boolVec_it integrality ,  Range rng ) const { 
  
  if( rng.second >= get_NItems() )
   throw( std::invalid_argument( "BinaryKnapsackBlock::get_Integrality: "
                                 "range not valid" ) );


  for( Index i = rng.first; i < rng.second ; ++i )
   *(integrality++) = v_I[ i ];
  }

/*--------------------------------------------------------------------------*/
 /// given a Subset of items nms return the vector of their integrality 

 void get_Integrality( boolVec_it integrality , Subset && nms ) const { 

  for( Index i : nms ) {
   
   if( i >= get_NItems() )
    throw( std::invalid_argument( "BinaryKnapsackBlock::get_Integrality: "
                                  "invalid index in nms" ) );

   *(integrality++) = v_I[ i ];
   }
  }

/*--------------------------------------------------------------------------*/
 /// get the vector of Integrality 

 c_boolVec & get_Integrality( void ) const { return( v_I ); }

/*--------------------------------------------------------------------------*/
 /// given an index i return the profit of item i 

 double get_Profit( Index i ) const { 
  if( i >= get_NItems() )
   throw( std::invalid_argument( "BinaryKnapsackBlock::get_Profit: "
                                 "invalid item" ) );
  return( v_P[ i ] ); 
  }

/*--------------------------------------------------------------------------*/
 /// given a range rng return the vector of profits of items in that range

 void get_Profits( dblVec_it profits , Range rng ) const { 
  
  if( rng.second >= get_NItems() )
   throw( std::invalid_argument( "BinaryKnapsackBlock::get_Profits: "
                                 "range not valid" ) );

  for( Index i = rng.first; i < rng.second ; ++i )
   *(profits++) = v_P[ i ];
  }

/*--------------------------------------------------------------------------*/
 /// given a Subset of items nms return the vector of their profits

 void get_Profits( dblVec_it profits , Subset && nms ) const { 

  for( Index i : nms ) {
   
   if( i >= get_NItems() )
    throw( std::invalid_argument( "BinaryKnapsackBlock::get_Profits: "
                                  "invalid index in nms" ) );

   *(profits++) = v_P[ i ];
   }
  }

/*--------------------------------------------------------------------------*/
 /// get the vector of Profits

 c_doubleVec & get_Profits( void ) const { return( v_P ); }

/*--------------------------------------------------------------------------*/
 /// given an index get a pointer to the corresponding variable

 ColVariable * get_Var( Index i ) const {
  if( i >= v_x.size() )
   throw( std::invalid_argument( "BinaryKnapsackBlock::get_Var: "
                                 "invalid variable" ) );
  return( const_cast< ColVariable * >( & v_x[ i ]  ) ); 
  }

/**@} ----------------------------------------------------------------------*/
/*--------------------- Methods for checking the Block ---------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for checking the Block
 *  @{ */

 /// returns true if the current solution is feasible
 /** Returns true if the solution encoded in the current value of the x 
  * Variables of the BinaryKnapsackBlock is feasible. This clearly requires 
  * the Variable of the BinaryKnapsackBlock to have been defined, i.e., that 
  * generate_abstract_variables() has been called prior to this method.
  *
  * If useabstract is true and the knapsack constraint has been constructed,
  * it is checked as the static methods RowConstraint::is_feasible() do: if
  * it is relaxed it is not checked, and if it cannot be compute()-d the
  * solution is infeasible. Otherwise it is checked out of the data.
  *
  * What "feasible" exactly means is decided by a tolerance and by whether it
  * is relative or absolute (see RowConstraint::rel_viol() and
  * RowConstraint::abs_viol()); the tolerance is used as is for the
  * Variable. They are to be found as:
  *
  * - if fsbc is a SimpleConfiguration< double >, then fsbc->f_value is the
  *   tolerance, which is relative; if it is a
  *   SimpleConfiguration< std::pair< double , int > >, then
  *   fsbc->f_value.first is the tolerance, which is relative if
  *   fsbc->f_value.second is nonzero and absolute otherwise;
  *
  * - otherwise, if f_BlockConfig is not nullptr, the same holds for
  *   f_BlockConfig->f_is_feasible_Configuration;
  *
  * - otherwise, the tolerance is Block::DefaultFeasTol, and it is
  *   relative. */

 bool is_feasible( bool useabstract = false , 
                   Configuration * fsbc = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// returns true if the solution in the Solution is feasible
 /** Returns true if the solution that the given BinaryKnapsackSolution holds
  * is feasible: the values are read out of it and checked against the data of
  * the problem, i.e., the bounds and the integrality of the items, the ones
  * that are fixed and the capacity, so that the Variable of the
  * BinaryKnapsackBlock are neither needed nor touched
  * [see Block::is_sol_feasible()]. The feasible region being bounded, a
  * Solution that says it holds a direction is not feasible. */

 bool is_sol_feasible( Solution * sol ,
		       Configuration * fsbc = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// is_sol_feasible() reads the Solution, the Variable are left alone

 [[nodiscard]] bool is_sol_feasible_physical( void ) const override {
  return( true );
  }


/*--------------------------------------------------------------------------*/
 /// returns true if the Binary Knapsack problem is empty.
 /** Returns true if the Binary Knapsack problem is empty. 
  * If the Capacity C of the Knapsack is positive, then x = 0 is a feasible 
  * solution and the problem is not empty. Otherwise the only way the Binary 
  * Knapsack problem could be empty is when the capacity is negative and there 
  * are not enough items with negative weights whose total weights is <= C.
  * The method is_empty() checks this condition. */

 bool is_empty( bool useabstract = false ,
                Configuration * optc = nullptr ) override;

/** @} ---------------------------------------------------------------------*/
/*------------------------- Methods for R3 Blocks --------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for R3 Blocks
 *  @{ */

 /// gets an R3 Block of BinaryKnapsackBlock currently only the copy one
 /** Gets an R3 Block of the BinaryKnapsackBlock. The list of currently 
  * supported R3 Block is:
  *
  * - r3bc == nullptr: the copy (a BinaryKnapsackBlock identical to this)
  */

 Block * get_R3_Block( Configuration *r3bc = nullptr , Block * base = nullptr ,
                       Block * father = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// maps back the solution from a copy BinaryKnapsackBlock to the current one
 /** Maps back the solution from a copy BinaryKnapsackBlock to the current one
  */

 void map_back_solution( Block *R3B , Configuration *r3bc = nullptr ,
                         Configuration *solc = nullptr ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// maps the solution of the current BinaryKnapsackBlock to a copy.
 /** Maps the solution of the current BinaryKnapsackBlock to a copy. */

 void map_forward_solution( Block *R3B , Configuration *r3bc = nullptr ,
                            Configuration *solc = nullptr ) override;

/** @} ---------------------------------------------------------------------*/
/*----------------------- Methods for handling Solution --------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for handling Solution
 *  @{ */

/// returns a BinaryKnapsackSolution representing the current solution of this
/// BinaryKnapsackBlock
 /** Returns a BinaryKnapsackSolution representing the current solution status
  * of this BinaryKnapsackBlock.
  *
  * Note that BinaryKnapsackBlock may not contain the required solution,
  * if the corresponding Variable/Constraint have not been constructed yet:
  * this throws an exception, unless emptys = true, in which case the
  * BinaryKnapsackSolution object is only prepped for getting a solution, but 
  * it is not really getting one now.
  *
  * Note that, although the method clearly returns a BinaryKnapsackSolution, 
  * formally the return type is Solution *. This is because it is not possible
  * to forward declare BinaryKnapsackSolution as a derived class from 
  * Solution, nor to define BinaryKnapsackSolution before BinaryKnapsackBlock
  * because the former uses some type information declared in the latter. */ 

 Solution * get_Solution( Configuration * solc = nullptr, 
                          bool emptys = true ) override;

/*--------------------------------------------------------------------------*/
 /// returns the objective value of the current solution

 RealObjective::OFValue get_objective_value( void ) {
  if( ! ( AR & HasObj ) )  // the objective is not there
   return( Inf< RealObjective::OFValue >() );
  f_obj.compute();
  return( f_obj.value() );
  }

/*--------------------------------------------------------------------------*/
 /// given an index gets the solution of the corresponding item

 double get_x( Index i ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// get a contiguous interval of the solution

 void get_x( dblVec_it xSol , Range rng = INFRange ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// get the solution for an arbitrary subset of items

 void get_x( dblVec_it xSol , c_Subset & nms ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// return the dual value of the knapsack constraint
 /** Returns the dual value of the knapsack constraint; this only makes sense
  * if all the variables are continuous. */

 double get_dual( void ) const { return( f_cnst.get_dual() ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// set the dual value of the knapsack constraint
 /** Set the dual value of the knapsack constraint; this only makes sense
  * if all the variables are continuous. */

 void set_dual( RowConstraint::c_RHSValue d_value ) {  
  f_cnst.set_dual( d_value );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// given an index, set the solution of the corresponding item

 void set_x( Index i , double value );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// set a contiguous interval of the solution

 void set_x( c_dblVec_it xSol , Range rng = INFRange );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// set the solution for an arbitrary subset of items

 void set_x( c_dblVec_it xSol , c_Subset & nms );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// given an index i return true if the corresponding variable is fixed

 bool is_fixed( Index i ) const;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// get a reference to v_fxd

 const std::vector< unsigned char > & get_fxd() const { return( v_fxd ); }

/** @} ---------------------------------------------------------------------*/
/*-------------------- Methods for handling Modification -------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for handling Modification
 *  @{ */

 /// returns true if there is any Solver "listening to this Block"
 /** Returns true if there is any Solver "listening to this 
  * BinaryKnapsackBlock", or if the BinaryKnapsackBlock has to "listen" 
  * anyway because the "abstract" representation is constructed, and therefore
  * "abstract" Modification have to be generated anyway to keep the two 
  * representations in sync.
  *
  * No, this should not be needed. In fact, if the "abstract" representation
  * is modified with the default eModBlck value of issueMod, it is issued
  * irrespectively to the value of anyone_there(); see Observer::issue_mod().
  * If the value of issueMod is anything else the  "abstract" representation
  * has been modified already and there is no point in issuing the
  * Modification.
  * Note that that Observer::issue_mod() does not check if the "abstract"
  * representation has been constructed, but this is clearly not
  * necessary, as the Modification we are speaking of are issued while
  * changing the "abstract" representation, if that has not been
  * constructed then it cannot issue Modification

 bool anyone_there( void ) const override {
  return( AR ? true : Block::anyone_there() );
  }
 */
/*--------------------------------------------------------------------------*/ 
 /** Method for handling Modification. 
  *
  * The version of BinaryKnapsackBlock has to intercept any "abstract 
  * Modification" that modifies the "abstract representation" of the 
  * BinaryKnapsackBlock, and "translate" them into both changes of the actual 
  * data structures and corresponding "physical Modification". These 
  * Modification are those for which Modification::concerns_Block() is true. 
  * Note, however, that before sending the Modification to the Solver and/or 
  * the father Block, the concerns_Block() value is set to false. This is 
  * because once it is passed through this method, the "abstract Modification" 
  * has "already done its duty" of providing the information to the 
  * BinaryKnapsackBlock, and this must not be repeated.
  * 
  * The following "abstract Modification" are handled:
  *
  * - GroupModification, that are simply unpacked into the individual
  *   sub-[Group]Modification and dealt with individually;
  *
  * - C05FunctionModRngd and C05FunctionModSbst changing coefficients coming
  *   from the LinearFunction into the Objective or from the LinearFunction 
  *   into the Constraint;
  *
  * - RowConstraintMod changing the RHS of the Constraint;
  *
  * - VariableMod fixing and un-fixing a ColVariable;
  *
  * - ObjectiveMod changing the sense of the objective function. 
  *
  * The LinearFunction of the Objective and that of the Constraint have one
  * term per item, in the order of the items, hence a FunctionModVars
  * adding a Variable to either of them or removing one from it leads to an
  * exception being thrown: a term is taken out by setting its coefficient
  * to 0. Any other Modification leaves the data as they are.
  *
  * Note: any "physical" Modification resulting from processing an "abstract"
  *       one will be sent to the same channel (chnl). */

 void add_Modification( sp_Mod mod , ChnlName chnl = 0 ) override;

/** @} ---------------------------------------------------------------------*/
/*--------- METHODS FOR PRINTING & SAVING THE BinaryKnapsackBlock ----------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for printing & saving the BinaryKnapsackBlock
 *  @{ */

 /// print the BinaryKnapsackBlock on an ostream
 /** Print information about the BinaryKnapsackBlock with the given verbosity
  * level. */ 

 void print( std::ostream & output , char vlvl = 0 ) const override;

/*--------------------------------------------------------------------------*/
/// extends Block::serialize( netCDF::NcGroup )
/** Extends Block::serialize( netCDF::NcGroup ) to the specific format of a
 * BinaryKnapsackBlock. See BinaryKnapsackBlock::deserialize(netCDF::NcGroup) 
 * for details of the format of the created netCDF group. */

 void serialize( netCDF::NcGroup & group ) const override;

/** @} ---------------------------------------------------------------------*/
/*------------- METHODS FOR ADDING / REMOVING / CHANGING DATA --------------*/
/*--------------------------------------------------------------------------*/
/** @name Changing the data of the BinaryKnapsack instance
 *
 * All the methods in this section have two parameters issueMod and issueAMod
 * which control if and how the, respectively, "physical Modification" and
 * "abstract Modification" corresponding to the change have to be issued, and
 * where (to which channel). The format of the parameters is that of
 * Observer::make_par(), except that the value eModBlck is ignored and
 * treated it as if it were eNoBlck [see Observer::issue_pmod()]. This is
 * because it makes no sense to issue an "abstract" Modification with
 * concerns_Block() == true, since the changes in the BinaryKnapsackBlock have 
 * surely been done already, and this is just not possible for a "physical"
 * Modification.
 *  @{ */

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// given an index and a value, fix the corresponding variable
 /** Fixes the value of the variable \p i to 0 or 1 depending on the value of
  * \p value; however, if \p is fixed already then the value of \p i is not
  * changed, even if it differs from \p value. */

 void fix_x( bool value , Index i , ModParam issueMod = eNoBlck ,
                                    ModParam issueAMod = eNoBlck ); 

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// fix variables of a contiguos interval of indices
 /** Fixes the value of the variables whose names are in the interval
  * specified by \p rng to the values specified by \p value; that is, the
  * variable rng.first + h takes value 1 if *( value + h ) == true and 0
  * otherwise. \p value is assumed to point to an array at least as long as
  * rng.second - rng.first, except if rng.second is larger than the number
  * of variables, in which case is taken to mean "up until the end", and
  * \p value need only be correspondingly long.
  * Note that if any of the variable is fixed already then its value is not
  * changed, even if it differs from what \p value would dictate. */

 void fix_x( c_boolVec_it value , Range rng = INFRange , 
             ModParam issueMod = eNoBlck , ModParam issueAMod = eNoBlck ); 

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// fix variables of an arbitrary subsets of indices
 /** Fixes the value of the variables whose names are in the Subset \p nms
  * to the values specified by \p value; that is, the variable nms[ h ] takes
  * value 1 if *( value + h ) == true and 0 otherwise. \p value is assumed to
  * point to an array at least as long as nms.size(). \p nms is assumed to be
  * ordered in increasing sense if ordered == true, and of course it must
  * only contain names < get_NItems().
  * Note that if any of the variable is fixed already then its value is not
  * changed, even if it differs from what \p value would dictate. */

 void fix_x( c_boolVec_it value , Subset && nms , bool ordered = false ,
             ModParam issueMod = eNoBlck , ModParam issueAMod = eNoBlck ); 

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// given an index, unfixes the corresponding variable

 void unfix_x( Index i , ModParam issueMod = eNoBlck ,
                         ModParam issueAMod = eNoBlck ); 

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// unfix variables of a contiguos interval of indices

 void unfix_x( Range rng = INFRange , 
               ModParam issueMod = eNoBlck , ModParam issueAMod = eNoBlck ); 

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// unfix variables of an arbitrary subsets of indices

 void unfix_x( Subset && nms , bool ordered = false ,
               ModParam issueMod = eNoBlck , ModParam issueAMod = eNoBlck ); 

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// given an index i change the weight of item i

 void chg_weight( double NWeight , Index item , 
                  ModParam issueMod = eNoBlck ,
                  ModParam issueAMod = eNoBlck ); 

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// change the weights of a contiguous interval of items
 /** The i-th element of \p NWeight is the new weight of item
  * rng.first + i; \p NWeight has to be at least as long as \p rng, once
  * \p rng is restricted to the items there are. */

 void chg_weights( MF_dbl_sp NWeight , Range rng = INFRange ,
                   ModParam issueMod = eNoBlck ,
                   ModParam issueAMod = eNoBlck );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// change the weights of an arbitrary subsets of items
 /** The k-th element of \p NWeight is the new weight of item nms[ k ];
  * \p NWeight has to be at least as long as \p nms. */

 void chg_weights( MF_dbl_sp NWeight ,
                   Subset && nms , bool ordered = false ,
                   ModParam issueMod = eNoBlck ,
                   ModParam issueAMod = eNoBlck );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// given an index i change the boolean vector that tell which variable is 
 /// continuous and which integer (integraliy vector)

 void chg_integrality( bool NIntegrality , Index item , 
                       ModParam issueMod = eNoBlck ,
                       ModParam issueAMod = eNoBlck ); 

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// change the integrality vector of a contiguous interval of items

 void chg_integrality( c_boolVec_it NIntegrality , Range rng = INFRange , 
                       ModParam issueMod = eNoBlck ,
                       ModParam issueAMod = eNoBlck ); 

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// change the weights of an arbitrary subsets of items

 void chg_integrality( c_boolVec_it NIntegrality , 
                       Subset && nms , bool ordered = false ,  
                       ModParam issueMod = eNoBlck ,
                       ModParam issueAMod = eNoBlck );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// given an index i change the profit of item i 

 void chg_profit( double NProfit , Index item , 
                  ModParam issueMod = eNoBlck ,
                  ModParam issueAMod = eNoBlck ); 

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// change the profits of a contiguous interval of items
 /** The i-th element of \p NProfit is the new profit of item
  * rng.first + i; \p NProfit has to be at least as long as \p rng, once
  * \p rng is restricted to the items there are. */

 void chg_profits( MF_dbl_sp NProfit , Range rng = INFRange ,
                   ModParam issueMod = eNoBlck ,
                   ModParam issueAMod = eNoBlck );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// change the profits of an arbitrary subsets of items
 /** The k-th element of \p NProfit is the new profit of item nms[ k ];
  * \p NProfit has to be at least as long as \p nms. */

 void chg_profits( MF_dbl_sp NProfit ,
                   Subset && nms , bool ordered = false ,
                   ModParam issueMod = eNoBlck ,
                   ModParam issueAMod = eNoBlck );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// change the capacity of the Knapsack

 void chg_capacity( double NC , ModParam issueMod = eNoBlck ,
                                ModParam issueAMod = eNoBlck ); 

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// change the capacity of the Knapsack
 /** Curious Range version of chg_capacity(), that takes the first element
  * pointed by \p NC as the new capacity (unless \p rng is empty, in which
  * case it does nothing. Only exists in order to be able to put it in the
  * methods factory with the standard Range signature. */

 void chg_capacity( MF_dbl_sp NC , Range rng = INFRange ,
                    ModParam issueMod = eNoBlck ,
                    ModParam issueAMod = eNoBlck ) {
  if( rng.second <= rng.first )  // the Range is empty
   return;                       // silently return

  if( NC.empty() )
   throw( std::invalid_argument( "BinaryKnapsackBlock::chg_capacity: no "
				 "value in the span" ) );

  chg_capacity( NC.front() , issueMod , issueAMod );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// set the sense of the objective function

 void set_objective_sense( bool sense , ModParam issueMod = eNoBlck ,
                                        ModParam issueAMod = eNoBlck ); 

/** @} ---------------------------------------------------------------------*/
/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*-------------------------- PROTECTED METHODS -----------------------------*/
/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/*--------------------------- PROTECTED FIELDS  ----------------------------*/
/*--------------------------------------------------------------------------*/

 double f_C;           ///< the Capacity of the Knapsack
 doubleVec v_W;        ///< vector of Weights          
 doubleVec v_P;        ///< vector of Profits
 boolVec v_I;          ///< vector of boolean for what variable are discrete
 Index countCont;      ///< counter for the umber of continuous variables

 unsigned char AR;     ///< bit-wise coded: what abstract is there

 static constexpr unsigned char HasVar = 1;
 ///< first bit of AR == 1 if the Variable have been constructed
 static constexpr unsigned char HasObj = 2;
 ///< second bit of AR == 1 if the Objective has been constructed
 static constexpr unsigned char HasCns = 4;
 ///< third bit of AR == 1 if the Constraint has been constructed

 bool f_sense;         ///< the sense of the objective
                       /** f_sense = true for maximization
                        *  f_sense = false for minimization */

 double f_cond_lower;            ///< conditional lower bound, can be +INF
 double f_cond_upper;            ///< conditional upper bound, can be -INF

 std::vector< unsigned char > v_fxd;  ///< vector saying how the x are fixed
                                      /* < v_fxd[ i ] indicates if x_i is
                                       * fixed, with the following encoding:
                                       * 0 = not fixed , 
                                       * 1 = fixed to 0 , 
                                       * 2 = fixed to 1                     */


 std::vector< ColVariable > v_x; ///< the static binary/continuous variables
 FRowConstraint f_cnst;          ///< the static constraint 
 FRealObjective f_obj;           ///< the (linear) objective function

 int f_form = 0;     ///< the formulation [see generate_abstract_constraints()]

 /// the integer weights W' of the arc-flow formulation
 std::vector< long > v_af_w;
 long f_af_cap = 0;  ///< the capacity C' of the arc-flow formulation

 std::list< ColVariable > l_af_arc;      ///< the arc Variable
 std::list< FRowConstraint > l_af_flow;  ///< the flow conservation rows
 std::vector< FRowConstraint > v_af_link;  ///< the rows X[ i ] = flow

 /// the node ( i , s ) of the arc-flow graph, as i * ( C' + 1 ) + s
 using af_node = std::uint64_t;

 /// the flow conservation row of each node in the formulation
 std::unordered_map< af_node , FRowConstraint * > m_af_flow;

 /// the arcs in the formulation, as 2 * tail + the value given to X[ i ]
 std::unordered_set< af_node > s_af_arc;

 /// the arc Variable of each arc in the formulation
 std::unordered_map< af_node , ColVariable * > m_af_var;

 /// the solutions whose paths have been added to the formulation
 std::set< std::vector< bool > > s_af_sol;

/*--------------------------------------------------------------------------*/
/*--------------------- PRIVATE PART OF THE CLASS --------------------------*/
/*--------------------------------------------------------------------------*/

 private:

/*--------------------------------------------------------------------------*/
/*-------------------------- PRIVATE METHODS -------------------------------*/
/*--------------------------------------------------------------------------*/

 void guts_of_destructor( void );

 void guts_of_add_Modification( c_p_Mod mod , ChnlName chnl );

 void compute_conditional_bounds( void );

 void af_generate( void );

 std::vector< af_node > af_all_arcs( void ) const;

 void af_add_source( ModParam issueMod );

 void af_start( ModParam issueMod );

 std::vector< std::vector< bool > > af_penalty_paths( double frac ,
                                                      double eps = -1 ,
                                                      double cap = 0 ,
                                                      bool late = false )
  const;

 std::vector< std::vector< bool > > af_flow_paths( void ) const;

 bool af_path( const std::vector< bool > & x ,
               std::vector< af_node > & path ) const;

 bool af_add_paths( const std::vector< std::vector< bool > > & paths ,
                    ModParam issueMod );

 void af_add_arcs( const std::vector< af_node > & arcs , ModParam issueMod );

 void af_no_change( const char * method ) const;

 int p2i_x( const Variable * var ) const {
  return( std::distance( v_x.data() ,
       static_cast< const ColVariable * >( var ) ) ); 
  }

/*--------------------------------------------------------------------------*/
/// register BinaryKnapsackBlock methods into the method factories
/** Although in general private methods should not be commented, this one is
 * because it does the registration of the following BinaryKnapsackBlock
 * methods:
 *
 * - chg_weights() (both range and subset version)
 *
 * - chg_profits() (both range and subset version)
 *
 * - chg_capacity() (range version)
 *
 * into the corresponding method factories, at the first call only. */

 static void static_initialization( void )
 {
  // the methods are registered only at the first call, the method being
  // called again for each derived class that does not redefine it [see
  // Block::static_initialization()]
  static bool registered = false;
  if( registered )
   return;
  registered = true;

  /*!! does not work: TODO,
       - implement fix_it() meaning "at the current value"
       - extend the methods factory for bool input
       - provide a passthrough version taking double iterators and
         converting them to bool

  register_method< BinaryKnapsackBlock , Range >(
   "BinaryKnapsackBlock::fix_x" , & BinaryKnapsackBlock::fix_x );

  register_method< BinaryKnapsackBlock , Subset && , bool >(
   "BinaryKnapsackBlock::fix_x" , & BinaryKnapsackBlock::fix_x );

 register_method< BinaryKnapsackBlock , Range >(
   "BinaryKnapsackBlock::unfix_x" , & BinaryKnapsackBlock::fix_x );

  register_method< BinaryKnapsackBlock , Subset && , bool >(
   "BinaryKnapsackBlock::unfix_x" , & BinaryKnapsackBlock::fix_x );

  register_method< BinaryKnapsackBlock , Range >(
   "BinaryKnapsackBlock::chg_integrality" ,
   & BinaryKnapsackBlock::chg_integrality );

  register_method< BinaryKnapsackBlock , Subset && , bool >(
   "BinaryKnapsackBlock::chg_integrality" ,
   & BinaryKnapsackBlock::chg_integrality );
   !!*/

  register_method< BinaryKnapsackBlock , MF_dbl_sp , Range >(
   "BinaryKnapsackBlock::chg_weights" , & BinaryKnapsackBlock::chg_weights );

  register_method< BinaryKnapsackBlock , MF_dbl_sp , Subset && , bool >(
   "BinaryKnapsackBlock::chg_weights" , & BinaryKnapsackBlock::chg_weights );

  register_method< BinaryKnapsackBlock , MF_dbl_sp , Range >(
   "BinaryKnapsackBlock::chg_profits" , & BinaryKnapsackBlock::chg_profits );

  register_method< BinaryKnapsackBlock , MF_dbl_sp , Subset && , bool >(
   "BinaryKnapsackBlock::chg_profits" , & BinaryKnapsackBlock::chg_profits );

  register_method< BinaryKnapsackBlock , MF_dbl_sp , Range >(
   "BinaryKnapsackBlock::chg_capacity" , & BinaryKnapsackBlock::chg_capacity );

  }  // end( static_initialization )

/*--------------------------------------------------------------------------*/
/*---------------------------- PRIVATE FIELDS ------------------------------*/
/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h; // insert BinaryKnapsackBlock in the Block factory

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

 }; // end( class( BinaryKnapsackBlock ) )

/*--------------------------------------------------------------------------*/
/*--------------------- CLASS BinayKnapsackBlockMod ------------------------*/
/*--------------------------------------------------------------------------*/
/// derived class from Modification for modifications to a BinaryKnapsackBlock

class BinaryKnapsackBlockMod : public Modification {

/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/

 public:

/*---------------------------- PUBLIC TYPES --------------------------------*/
 /// public enum for the types of BinaryKnapsackBlockMod
 
 enum BinaryKnapsackBlock_mod_type {
  eChgWeight = 0  ,   ///< change the item weight
  eChgProfit      ,   ///< change the item profit
  eChgIntegrality ,   ///< change the variable integrality constraint
  eChgCapacity    ,   ///< change the Knapsack capacity
  eFixX           ,   ///< fix a variable x
  eUnfixX         ,   ///< unfix a variable x
  eChgSense           ///< change the sense of the objective
  };

 /// what a Modification of the given type changes
 /** What a Modification of the given type changes of the model [see
  * Modification::ModConcern], which is what changes() says and what the
  * methods that issue it ask before issuing it [see Observer::issue_pmod()]:
  * the weights are the coefficients of the knapsack Constraint and the
  * capacity its side, the profits and the sense are the Objective, fixing a
  * variable makes the feasible region shrink and unfixing it makes it grow,
  * and the integrality is that of the Variable. */

 static ModConcern changes_of( int type ) {
  switch( type ) {
   case( eChgWeight ):
    return( eModPhys | eModCnsCoef | eRegnShrink | eRegnGrow );
   case( eChgProfit ):
   case( eChgSense ):
    return( ePhysObj );
   case( eChgIntegrality ):
    return( eModPhys | eModVarType | eRegnShrink | eRegnGrow );
   case( eChgCapacity ):
    return( ePhysSides );
   case( eFixX ):
    return( eModPhys | eModVarData | eRegnShrink );
   case( eUnfixX ):
    return( eModPhys | eModVarData | eRegnGrow );
   default:
    return( eModPhys | eEffAny );
   }
  }

 /// what a Modification of the given type changes, knowing which way
 /** As changes_of( int ), when it is known whether some of the values have
  * gone up (\p up) and whether some have gone down (\p down). The
  * variables are binary, hence nonnegative: a weight that goes up can only
  * make the region shrink, one that goes down only make it grow, a capacity
  * that goes up only make it grow and one that goes down only make it
  * shrink, and a profit that goes up (down) can only make the objective
  * increase (decrease), whatever the sense. Both, or neither, give the
  * effects of changes_of( int ). */

 static ModConcern changes_of( int type , bool up , bool down ) {
  const ModConcern c = changes_of( type );
  if( up == down )
   return( c );
  switch( type ) {
   case( eChgWeight ):
    return( ( c & ~eEffAny ) | ( up ? eRegnShrink : eRegnGrow ) );
   case( eChgCapacity ):
    return( ( c & ~eEffAny ) | ( up ? eRegnGrow : eRegnShrink ) );
   case( eChgProfit ):
    return( ( c & ~eEffAny ) | ( up ? eObjUp : eObjDown ) );
   default:
    return( c );
   }
  }

/*---------------------- CONSTRUCTOR & DESTRUCTOR --------------------------*/

 /// constructor: takes the BinaryKnapsackBlock, the type and, if given,
 /// what it changes [see changes_of()]

 BinaryKnapsackBlockMod( BinaryKnapsackBlock * const fblock , int type )
  : Modification( changes_of( type ) ) , f_Block( fblock ) , f_type( type )
  {}

 BinaryKnapsackBlockMod( BinaryKnapsackBlock * const fblock , int type ,
                         ModConcern c )
  : Modification( c ) , f_Block( fblock ) , f_type( type ) {}

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 virtual ~BinaryKnapsackBlockMod() = default;   ///< destructor, does nothing

/*-------------------- PUBLIC METHODS OF THE CLASS -------------------------*/

 /// returns the [BinaryKnapsack]Block to which the BinaryKnapsackBlockMod 
 /// refers

 Block * get_Block( void ) const override { return( f_Block ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// accessor to the type of modification

 int type( void ) const { return( f_type ); }

/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/

 protected:

/*-------------------------- PROTECTED METHODS -----------------------------*/
 /// print the BinaryKnapsackBlockMod

 void print( std::ostream &output ) const override {
  output << "BinaryKnapsackBlockMod[" << this << "]: ";
  switch( f_type ) {
   case( eChgWeight ):  output << "change weight "; break;
   case( eChgProfit ):  output << "change profit "; break;
   case( eChgIntegrality ): output << "change integrality "; break;
   case( eChgCapacity ):  output << "change capacity "; break;
   case( eFixX ):  output << "fix x "; break;
   case( eUnfixX ):  output << "unfix x "; break;
   case( eChgSense ):  output << "change objective sense "; break;
   }
  }

/*--------------------- PROTECTED FIELDS OF THE CLASS ----------------------*/

 BinaryKnapsackBlock * f_Block;
  ///< pointer to the BinaryKnapsackBlock to which the modification refers

 int f_type;   ///< type of modification

/*--------------------------------------------------------------------------*/

 };  // end( class( BinaryKnapsackBlockMod ) )

/*--------------------------------------------------------------------------*/
/*----------------- CLASS BinaryKnapsackBlockRngdMod -----------------------*/
/*--------------------------------------------------------------------------*/
/// derived from BinaryKnapsackBlockMod for "ranged" modifications
/** Derived class from BinaryKnapsackBlockMod to describe "ranged" 
 * modifications to a BinaryKnapsackBlock, i.e., modifications that apply to 
 * an interval of items. */

class BinaryKnapsackBlockRngdMod : public BinaryKnapsackBlockMod
{

/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/

 public:

/*---------------------- CONSTRUCTOR & DESTRUCTOR --------------------------*/

 /// constructor: takes the BinaryKnapsackBlock, the type, the range and,
 /// if given, what it changes [see BinaryKnapsackBlockMod::changes_of()]

 BinaryKnapsackBlockRngdMod( BinaryKnapsackBlock * const fblock , 
           int type , Block::Range rng )
  : BinaryKnapsackBlockMod( fblock , type ) , f_rng( rng ) {}

 BinaryKnapsackBlockRngdMod( BinaryKnapsackBlock * const fblock ,
                             int type , Block::Range rng , ModConcern c )
  : BinaryKnapsackBlockMod( fblock , type , c ) , f_rng( rng ) {}

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 virtual ~BinaryKnapsackBlockRngdMod() = default;   ///< destructor

/*-------------------- PUBLIC METHODS OF THE CLASS -------------------------*/

 /// accessor to the range

 Block::c_Range & rng( void ) const { return( f_rng ); }
 
/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/

 protected:

/*-------------------------- PROTECTED METHODS -----------------------------*/
 /// print the BinaryKnapsackBlockRngdMod

 void print( std::ostream &output ) const override {
  BinaryKnapsackBlockMod::print( output );
  output << "[ " << f_rng.first << ", " << f_rng.second << " )" << std::endl;
  }

/*--------------------- PROTECTED FIELDS OF THE CLASS ----------------------*/

 Block::Range f_rng;     ///< the range

/*--------------------------------------------------------------------------*/

 };  // end( class( BinaryKnapsackBlockRngdMod ) )

/*--------------------------------------------------------------------------*/
/*-------------------- CLASS BinaryKnapsackBlockSbstMod --------------------*/
/*--------------------------------------------------------------------------*/
/// derived from BinaryKnapsackBlockMod for "subset" modifications
/** Derived class from Modification to describe "subset" modifications to a
 * BinaryKnapsackBlock, i.e., modifications that apply to an arbitrary subset 
 * of items. */

class BinaryKnapsackBlockSbstMod : public BinaryKnapsackBlockMod {

/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/

 public:

/*---------------------- CONSTRUCTOR & DESTRUCTOR --------------------------*/

 ///< constructor: takes the BinaryKnapsackBlock, the type, and the subset
 /**< Constructor: takes the BinaryKnapsackBlock, the type, and the subset. 
  * As the && tells, nms is "consumed" by the constructor and its resources
  * become property of the BinaryKnapsackBlockSbstMod object. The second
  * form also takes what it changes [see BinaryKnapsackBlockMod::changes_of()].
  */

 BinaryKnapsackBlockSbstMod( BinaryKnapsackBlock * const fblock , 
           int type , Block::Subset && nms )
  : BinaryKnapsackBlockMod( fblock , type ) , f_nms( std::move( nms ) ) {}

 BinaryKnapsackBlockSbstMod( BinaryKnapsackBlock * const fblock ,
                             int type , Block::Subset && nms ,
                             ModConcern c )
  : BinaryKnapsackBlockMod( fblock , type , c ) ,
    f_nms( std::move( nms ) ) {}

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 virtual ~BinaryKnapsackBlockSbstMod() = default;  ///< destructor

/*-------------------- PUBLIC METHODS OF THE CLASS -------------------------*/

 /// accessor to the subset

 Block::c_Subset & nms( void ) const { return( f_nms ); }

/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/

 protected:

/*-------------------------- PROTECTED METHODS -----------------------------*/
 /// print the BinaryKnapsackBlockSbstMod

 void print( std::ostream &output ) const override {
  BinaryKnapsackBlockMod::print( output );
  output << "(# " << f_nms.size() << ")" << std::endl;
  }

/*--------------------- PROTECTED FIELDS OF THE CLASS ----------------------*/

 Block::Subset f_nms;   ///< the subset

/*--------------------------------------------------------------------------*/

 };  // end( class( BinaryKnapsackBlockSbstMod ) )

/*--------------------------------------------------------------------------*/
/*--------------------- CLASS BinaryKnapsackSolution -----------------------*/
/*--------------------------------------------------------------------------*/
/// a solution of a BinaryKnapsackBlock

class BinaryKnapsackSolution : public Solution {

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*------------------------------- FRIENDS ----------------------------------*/

 friend BinaryKnapsackBlock;        ///< make BinaryKnapsackBlock friend

/*----------- CONSTRUCTING AND DESTRUCTING BinaryKnapsackSolution ----------*/

 explicit BinaryKnapsackSolution() {}  ///< constructor

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// constructor taking (and moving in) the values of the variables

 explicit BinaryKnapsackSolution( std::vector< double > && x )
  : v_x( std::move( x ) ) {}

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 void deserialize( const netCDF::NcGroup & group ) override final;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 ~BinaryKnapsackSolution() override = default;
 ///< destructor: it is virtual, and empty

/*------ METHODS DESCRIBING THE BEHAVIOR OF A BinaryKnapsackSolution -------*/

 void read( const Block * const block ) override final;

 void write( Block * const block ) override final;

 void serialize( netCDF::NcGroup & group ) const override final;

 void print( std::ostream & output ) const override final;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 BinaryKnapsackSolution * scale( double factor ) const override final;

 void sum( const Solution * solution , double multiplier ) override final;

/*----------- METHODS FOR READING AND WRITING THE SOLUTION -----------------*/
 /// returns the values of the variables saved in this BinaryKnapsackSolution

 [[nodiscard]] const std::vector< double > & get_x( void ) const {
  return( v_x );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// sets the values of the variables saved in this BinaryKnapsackSolution
 /** Sets the values of the variables saved in this BinaryKnapsackSolution.
  * This is what a Solver fills the Solution with directly out of its own
  * data structures, rather than writing the solution in the Variable of the
  * BinaryKnapsackBlock and having it read back from there, which requires
  * the Variable to exist at all [see BinaryKnapsackSolver::get_Solution()].
  */

 void set_x( std::vector< double > && x ) { v_x = std::move( x ); }

 BinaryKnapsackSolution * clone( bool empty = false ) const override final;

/*---------------------- PRIVATE PART OF THE CLASS -------------------------*/

 private:

/*---------------------------- PRIVATE FIELDS ------------------------------*/
/// vector containing the values of the current solution. It contains doubles
/// to allow to store scaled solutions of some double factor

 std::vector< double > v_x;      ///< the variables

/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 }; // end( class( BinaryKnapsackSolution ) )

/*--------------------------------------------------------------------------*/
/*------------------- CLASS BinaryKnapsackBlockChange ----------------------*/
/*--------------------------------------------------------------------------*/
/// derived class from Change for a BinaryKnapsackBlock

class BinaryKnapsackBlockChange : public Change {

public:

/*---------------------------- PUBLIC TYPES --------------------------------*/
 /// public enum for the types of BinaryKnapsackBlockChange
 
 enum BinaryKnapsackBlock_chg_type {
  eChgWeight = 0  ,   ///< change the item weight
  eChgProfit      ,   ///< change the item profit
  eChgIntegrality ,   ///< change the variable integrality constraint
  eChgCapacity    ,   ///< change the Knapsack capacity
  eFixX           ,   ///< fix a variable x
  eUnfixX         ,   ///< unfix a variable x
  eChgSense       ,   ///< change the sense of the objective
  eEmpty
  };

/*---------------------- CONSTRUCTOR & DESTRUCTOR --------------------------*/
 
 BinaryKnapsackBlockChange( int type = eEmpty ,
                            std::vector< double > && data = {} ) : 
                            f_type( type ) , v_data( std::move( data ) ) {}

 ~BinaryKnapsackBlockChange() = default;            

/*-------------------- PUBLIC METHODS OF THE CLASS -------------------------*/

 void deserialize( const netCDF::NcGroup & group ) override {
  
  // read f_type
  auto ftype = group.getAtt( "BinaryKnapsackBlock_chg_type" );
  if( ftype.isNull() )
   throw( std::invalid_argument( "BinaryKnapsackBlockChange::deserialize: "
                                 "error reading "
                                 "BinaryKnapsackBlock_chg_type" ) );
  ftype.getValues( &f_type );

  // read v_data
  netCDF::NcDim ni = group.getDim( "dim" );
  netCDF::NcVar data = group.getVar( "Data" );
  if( data.isNull() )
   v_data.clear();
  else {
   v_data.resize( ni.getSize() );
   data.getVar( v_data.data() ); 
   } 

  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 void serialize( netCDF::NcGroup & group ) const override {
  
  // always call the method of the base class first
  Change::serialize( group );

  group.putAtt( "BinaryKnapsackBlock_chg_type" , netCDF::NcInt() ,  f_type );
  
  netCDF::NcDim ni = group.addDim( "dim" , v_data.size() );
  ( group.addVar( "Data" , 
                  netCDF::NcDouble() , ni ) ).putVar( v_data.data() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 Change * apply( Block * block , bool doUndo = false , 
                                 ModParam issueMod = eNoBlck , 
                                 ModParam issueAMod = eNoBlck ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// get a const reference to the data of the Change

 [[nodiscard]] const std::vector< double > & data( void ) const {
  return( v_data );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// number of items the Change acts upon
 /** Uniform polymorphic view of the set of items the Change acts upon (see
  * also item()), so that whoever applies the Change does not need to know
  * its concrete (ranged / subset) type; none in the base class. */

 [[nodiscard]] virtual Block::Index num_items( void ) const { return( 0 ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the index of the k-th item the Change acts upon (see num_items())

 [[nodiscard]] virtual Block::Index item( Block::Index k ) const {
  throw( std::logic_error( "BinaryKnapsackBlockChange::item: the Change "
                           "acts upon no items" ) );
  }

 void load( int type , const std::vector< double > & data = {} ) {

  if( type == eEmpty ) {
   f_type = type;         // update type
   v_data = {};           // discard data (if provided)
   return;
   }

  if( ( type == eChgSense ) || ( type == eChgCapacity ) ) {
   
   // check that data contains at least 1 entry (new sense or new capacity)
   if( ! data.size() )
    throw( std::invalid_argument( "BinaryKnapsackBlockChange::load: "
                                  "data not provided" ) );
   
   // update
   f_type = type;
   v_data = data;
   }
  else
   throw( std::invalid_argument( "BinaryKnapsackBlockChange::load: "
                                 "type not supported" ) );
  
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// accessor to the type of change

 int type( void ) const { return( f_type ); }

/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/

 protected:

/*-------------------------- PROTECTED METHODS -----------------------------*/
 /// print the BinaryKnapsackBlockChange

 void print( std::ostream &output ) const override {
  output << "BinaryKnapsackBlockChange[" << this << "]: ";
  switch( f_type ) {
   case( eChgWeight ):  output << "change weight "; break;
   case( eChgProfit ):  output << "change profit "; break;
   case( eChgIntegrality ): output << "change integrality "; break;
   case( eChgCapacity ):  output << "change capacity "; break;
   case( eFixX ):  output << "fix x "; break;
   case( eUnfixX ):  output << "unfix x "; break;
   case( eChgSense ):  output << "change objective sense "; break;
   case( eEmpty ): output << "Empty Change "; break;
   }
  
  output << std::endl << "New data: ";
  for( auto x : v_data )
   output << x << " ";
  output << std::endl;
  
  }

/*--------------------- PROTECTED FIELDS OF THE CLASS ----------------------*/

 int f_type;                      ///< type of change

 std::vector< double > v_data;    ///< data to change

private:

 SMSpp_insert_in_factory_h;

}; // end( class( BinaryKnapsackBlockChange ) )

/*--------------------------------------------------------------------------*/
/*----------------- CLASS BinaryKnapsackBlockRngdChange --------------------*/
/*--------------------------------------------------------------------------*/

class BinaryKnapsackBlockRngdChange : public BinaryKnapsackBlockChange {

public:

 static constexpr auto INFRange = BinaryKnapsackBlock::INFRange;

/*---------------------- CONSTRUCTOR & DESTRUCTOR --------------------------*/
 
 BinaryKnapsackBlockRngdChange( int type = eEmpty ,
                                std::vector< double > && data = {} ,
                                Block::Range rng = INFRange ) : 
                                BinaryKnapsackBlockChange( type , 
                                std::move( data ) ) , f_rng( rng ) {}  

 ~BinaryKnapsackBlockRngdChange() = default;            

/*-------------------- PUBLIC METHODS OF THE CLASS -------------------------*/

 void deserialize( const netCDF::NcGroup & group ) override {
  // read f_rng
  netCDF::NcDim ni = group.getDim( "RangeDim" );
  netCDF::NcVar rng = group.getVar( "Range" );
  rng.getVar( &f_rng );
  BinaryKnapsackBlockChange::deserialize( group ); 
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 void serialize( netCDF::NcGroup & group ) const override {
  BinaryKnapsackBlockChange::serialize( group );
  netCDF::NcDim ni = group.addDim( "RangeDim" , 2 );
  ( group.addVar( "Range" , netCDF::NcInt() , ni ) ).putVar( &f_rng );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 void load( int type , const std::vector< double > & data = {} , 
            Block::Range rng = INFRange ) {

  if( type == eEmpty ) {
   f_type = type;       // update type
   v_data = {};         // discard data (if provided)
   f_rng = INFRange;    // discard range (if provided)
   return;
   }
  
  if( ( type == eChgWeight ) || ( type == eChgProfit ) || 
      ( type == eChgIntegrality ) || ( type == eFixX ) || 
      ( type == eUnfixX ) ) {
   
   // check data size and range 
   if( data.size() != rng.second - rng.first )
    throw( std::invalid_argument( "BinaryKnapsackBlockRngdChange::load: "
                                  "data.size() != range size" ) );

   // update all the data
   f_type = type;
   v_data = data;
   f_rng = rng;
   }
  else
   throw( std::invalid_argument( "BinaryKnapsackBlockRngdChange::load: "
                                 "type not supported" ) );

  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 Change * apply( Block * block , bool doUndo = false , 
                                 ModParam issueMod = eNoBlck , 
                                 ModParam issueAMod = eNoBlck ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// accessor to f_rng

 Block::Range rng( void ) const { return( f_rng ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// number of items the Change acts upon (the width of the range)

 [[nodiscard]] Block::Index num_items( void ) const override {
  return( f_rng.second - f_rng.first );
  }

 /// the index of the k-th item the Change acts upon

 [[nodiscard]] Block::Index item( Block::Index k ) const override {
  return( f_rng.first + k );
  }

/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/

 protected:

/*-------------------------- PROTECTED METHODS -----------------------------*/
 /// print the BinaryKnapsackBlockRngdChange

 void print( std::ostream &output ) const override {
  BinaryKnapsackBlockChange::print( output );
  output << "Range: ";
  output << "[ " << f_rng.first << ", " << f_rng.second << " )" << std::endl;
  }

/*--------------------- PROTECTED FIELDS OF THE CLASS ----------------------*/

 Block::Range f_rng;                      ///< type of change

private:

 SMSpp_insert_in_factory_h;

}; // end( class( BinaryKnapsackBlockRngdChange ) )

/*--------------------------------------------------------------------------*/
/*----------------- CLASS BinaryKnapsackBlockSbstChange --------------------*/
/*--------------------------------------------------------------------------*/

class BinaryKnapsackBlockSbstChange : public BinaryKnapsackBlockChange {

public:

/*---------------------- CONSTRUCTOR & DESTRUCTOR --------------------------*/
 
 BinaryKnapsackBlockSbstChange( int type = eEmpty ,
                                std::vector< double > && data = {} ,
                                Block::Subset && nms = {} ) : 
                                BinaryKnapsackBlockChange( type , 
                                std::move( data ) ) , 
                                v_nms( std::move( nms ) ) {}

 ~BinaryKnapsackBlockSbstChange() = default;            

/*-------------------- PUBLIC METHODS OF THE CLASS -------------------------*/

 void deserialize( const netCDF::NcGroup & group ) override {
  // read v_nms
  netCDF::NcDim ni = group.getDim( "SubsetDim" );
  v_nms.resize( ni.isNull() ? 0 : ni.getSize() );
  if( ! v_nms.empty() )
   group.getVar( "Subset" ).getVar( v_nms.data() );
  BinaryKnapsackBlockChange::deserialize( group );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 void serialize( netCDF::NcGroup & group ) const override {
  BinaryKnapsackBlockChange::serialize( group );
  netCDF::NcDim ni = group.addDim( "SubsetDim" , v_nms.size() );
  auto nms = group.addVar( "Subset" , netCDF::NcInt() , ni );
  if( ! v_nms.empty() )
   nms.putVar( v_nms.data() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 void load( int type , const std::vector< double > & data = {} , 
            Block::Subset && nms = {} ) {

  if( type == eEmpty ) {
   f_type = type;       // update type
   v_data = {};         // discard data (if provided)
   v_nms = {};          // discard nms (if provided)
   return;
   }
  
  if( ( type == eChgWeight ) || ( type == eChgProfit ) || 
      ( type == eChgIntegrality ) || ( type == eFixX ) || 
      ( type == eUnfixX ) ) {
   
   // check data size and subset size 
   if( data.size() != nms.size() )
    throw( std::invalid_argument( "BinaryKnapsackBlockSbstChange::load: "
                                  "data.size() != nms.size()" ) );

   // update all the data
   f_type = type;
   v_data = data;
   v_nms = std::move( nms );
   }
  else
   throw( std::invalid_argument( "BinaryKnapsackBlockSbstChange::load: "
                                 "type not supported" ) );

  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 Change * apply( Block * block , bool doUndo = false , 
                                 ModParam issueMod = eNoBlck , 
                                 ModParam issueAMod = eNoBlck ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// accessor to f_nms

 Block::c_Subset & nms( void ) const { return( v_nms ); }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */
 /// number of items the Change acts upon (the size of the subset)

 [[nodiscard]] Block::Index num_items( void ) const override {
  return( v_nms.size() );
  }

 /// the index of the k-th item the Change acts upon

 [[nodiscard]] Block::Index item( Block::Index k ) const override {
  return( v_nms[ k ] );
  }

/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/

 protected:

/*-------------------------- PROTECTED METHODS -----------------------------*/
 /// print the BinaryKnapsackBlockSbstChange

 void print( std::ostream &output ) const override {
  BinaryKnapsackBlockChange::print( output );
  output << "Subset: ";
  output << "(# " << v_nms.size() << ")" << std::endl;
  for( auto i : v_nms )
   output << i << " ";
  output << std::endl;
  }

/*--------------------- PROTECTED FIELDS OF THE CLASS ----------------------*/

 Block::Subset v_nms;                      ///< subset of items to change

private:

 SMSpp_insert_in_factory_h;

}; // end( class( BinaryKnapsackBlockSbstChange ) )

} // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif /* __BinaryKnapsackBlock */

/*--------------------------------------------------------------------------*/
/*--------------------- End File BinaryKnapsackBlock.h ---------------------*/
/*--------------------------------------------------------------------------*/
