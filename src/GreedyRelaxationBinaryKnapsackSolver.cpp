/*--------------------------------------------------------------------------*/
/*------------- File GreedyRelaxationBinaryKnapsackSolver.cpp --------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the *concrete* class
 * GreedyRelaxationBinaryKnapsackSolver, which implements the Solver concept
 * [see Solver.h] for solving the continuous relaxation of a Knapsack problem
 * as represented by a BinaryKnapsackBlock. The handling of the instance (raw
 * mirror, Modification processing, normalization) and the greedy fill of
 * the solves from scratch are those of the base BinaryKnapsackSolver; the
 * greedy fill kept across the Changes (intIncremental == 1) is implemented
 * here.
 *
 * \author Federica Di Pasquale \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Filippo Magi \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * Copyright &copy by Antonio Frangioni, Federica Di Pasquale, Filippo Magi,
 *                   Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <limits>
#include <numeric>
#include <typeinfo>

#include "GreedyRelaxationBinaryKnapsackSolver.h"

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*---------------------------- LOCAL FUNCTIONS -----------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

/// p as a T * if the dynamic type of *p is exactly T, else nullptr
/** The addresses of the two type_info are compared, which does not walk the
 * class hierarchy as a dynamic_cast does (comparing the names of the types
 * as strings, when the type_info are not merged across shared libraries);
 * a nullptr is not a proof that *p is not a T (it may be of a class derived
 * from T, or have a type_info of another library), so the caller falls back
 * to a dynamic_cast. */

template< class T , class B >
T * exact_cast( B * p ) {
 return( ( p && ( & typeid( * p ) == & typeid( T ) ) )
         ? static_cast< T * >( p ) : nullptr );
 }

}  // end( unnamed namespace )

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register GreedyRelaxationBinaryKnapsackSolver to the factory

SMSpp_insert_in_factory_cpp_1( GreedyRelaxationBinaryKnapsackSolver );

/*--------------------------------------------------------------------------*/
/*------------ METHODS OF GreedyRelaxationBinaryKnapsackSolver -------------*/
/*--------------------------------------------------------------------------*/
/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
/*--------------------------------------------------------------------------*/

int GreedyRelaxationBinaryKnapsackSolver::compute( bool changedvars )
{
 lock();                     // lock the mutex

 if( f_incremental ) {
  const int status = inc_compute();
  unlock();
  return( status );
  }

 update_instance();          // process all the pending modifications

 if( ! f_norm_valid )      // profits / weights / sense changed:
  normalize_instance();    //  raw mirror -> normalized core
 else {                    // only the fixings changed, which
  follow_fixings();        //  set_fixing() has queued, followed
  if( f_fix_steps > f_N )  //  but not for too long [see
   refresh_fixings();      //  follow_fixings()]
  }

 obj = - Inf< double >();

 // the problem is empty iff the residual capacity is negative
 if( f_Cd < 0 ) {
  unlock();
  return( kInfeasible );
  }

 // solve the continuous knapsack, whose solution sync_x() writes
 obj = fractional_relaxation( f_fi );
 f_x_valid = false;

 // the critical item, for branch(); with no critical item any index will do
 f_ci = f_fi.orig >= 0 ? Index( f_fi.orig ) : ( f_N ? f_N - 1 : 0 );

 unlock();                   // unlock the mutex

 return( kOK );

 }  // end( GreedyRelaxationBinaryKnapsackSolver::compute )

/*--------------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/

void GreedyRelaxationBinaryKnapsackSolver::get_var_solution(
                                                      Configuration * solc )
{
 sync_x();
 auto BKB = static_cast< BinaryKnapsackBlock * >( f_Block );
 BKB->set_x( f_x.begin() );  // write the solution in BinaryKnapsackBlock

 }  // end( GreedyRelaxationBinaryKnapsackSolver::get_var_solution )

/*--------------------------------------------------------------------------*/
/*------------- METHODS FOR ADDING / REMOVING / CHANGING DATA --------------*/
/*--------------------------------------------------------------------------*/

std::vector< Change * > GreedyRelaxationBinaryKnapsackSolver::branch( void )
{
 f_bounds.clear();
 if( f_incremental )
  return( inc_branch() );

 // reduced-cost (Martello-Toth) pegging, when an incumbent is available: a
 // free integer item whose flip cannot beat it is stuck at its greedy value
 // throughout this subtree [see the branch() doc]; the pegged items are split
 // by the value they are stuck at
 Block::Subset peg0 , peg1;
 // the incumbent is the value of the best solution found by anybody, not
 // finite while there is none, and the pegging depends on it, so it is only
 // done while local tightenings are sound [see GlobalInformation.h]
 double cutoff = 0;
 const bool hasIncumbent = local_fixing_allowed() && incumbent( cutoff );
 if( hasIncumbent && ( f_fi.orig >= 0 ) ) {
  // the incumbent in the normalized (maximization) sense; the conservative
  // guard wards off pegging the optimum away by a floating-point whisker
  const double zmax = ( f_sense ? cutoff : - cutoff ) -
                      1e-9 * ( 1 + std::abs( cutoff ) );
  const Index ci = Index( f_fi.orig );
  const double rho = n_p[ ci ] / n_w[ ci ];   // critical efficiency
  // a gap above the largest margin of any item pegs nothing, and then no
  // item is looked at, nor any in a block of items whose largest margin is
  // below it; the slack keeps the rounding of the envelope from skipping a
  // scan that would peg
  const double gap = obj - zmax;
  const double slack = 1e-9 * ( 1 + std::abs( obj ) );
  if( gap <= max_margin( rho ) + slack ) {
   for( Index g = 0 ; g * MarginBlock < f_N ; ++g ) {
    if( gap > max_margin( rho , g + 1 ) + slack )
     continue;
    const Index last = std::min( ( g + 1 ) * MarginBlock , f_N );
    for( Index j = g * MarginBlock ; j < last ; ++j ) {
     if( ( ! n_in[ j ] ) || ( j == ci ) || ( ! v_I[ j ] ) )
      continue;  // not free, critical, or not integer
     const double xj = fractional_x( j );  // 0 or 1 (original space)
     const char yj = n_comp[ j ] ? char( 1 - xj ) : char( xj );
     const double margin =
       yj ? n_p[ j ] - rho * n_w[ j ] : rho * n_w[ j ] - n_p[ j ];
     if( obj - margin <= zmax )
      ( xj ? peg1 : peg0 ).push_back( j );
     }
    }
   }
  }

 // the two children fix the critical item to 0 and to 1; each also carries
 // the (subtree-valid) pegged fixings, folded into a GroupChange
 std::vector< Change * > branches( 2 );
 for( int b = 0 ; b < 2 ; ++b ) {
  Change * crit = new BinaryKnapsackBlockRngdChange(
                       BinaryKnapsackBlockChange::eFixX ,
                       std::vector< double >{ double( b ) } ,
                       std::make_pair( f_ci , f_ci + 1 ) );
  if( peg0.empty() && peg1.empty() ) {
   branches[ b ] = crit;
   continue;
   }
  auto grp = new GroupChange();
  grp->add( crit );
  // the second child takes the pegged items, the first a copy of them
  auto items = [ b ]( Block::Subset & peg ) {
   return( b ? std::move( peg ) : Block::Subset( peg ) );
   };
  if( const auto n0 = peg0.size() )
   grp->add( new BinaryKnapsackBlockSbstChange(
                  BinaryKnapsackBlockChange::eFixX ,
                  std::vector< double >( n0 , 0 ) , items( peg0 ) ) );
  if( const auto n1 = peg1.size() )
   grp->add( new BinaryKnapsackBlockSbstChange(
                  BinaryKnapsackBlockChange::eFixX ,
                  std::vector< double >( n1 , 1 ) , items( peg1 ) ) );
  branches[ b ] = grp;
  }

 return( branches );

 }  // end( GreedyRelaxationBinaryKnapsackSolver::branch )

/*--------------------------------------------------------------------------*/

Change * GreedyRelaxationBinaryKnapsackSolver::apply( Change * chg ,
						      bool doUndo )
{
 // the step of a tree, a Range (un)fixing with no undo asked, which is what
 // a move between two nodes applies at nearly every step, is told by its
 // exact type and applied with no further test
 if( ! doUndo )
  if( const auto rngd = exact_cast< BinaryKnapsackBlockRngdChange >( chg ) )
   if( ( rngd->type() == BinaryKnapsackBlockChange::eFixX ) ||
       ( rngd->type() == BinaryKnapsackBlockChange::eUnfixX ) ) {
    if( f_incremental )
     return( inc_step( rngd ) );
    f_x_valid = false;  // the fixed items change [see sync_x()]
    fix_range( *rngd );
    return( nullptr );
    }

 // a GroupChange (e.g., the composed undo of branching plus separation, see
 // BranchAndXSolver) is applied by decomposing it; the sub-undos are
 // composed back in reverse order; the Change of the Block, which a step
 // of the tree is, is tested first, by its exact type before any
 // dynamic_cast, since a tree applies a great many of them
 BinaryKnapsackBlockChange * CHG =
  exact_cast< BinaryKnapsackBlockRngdChange >( chg );
 if( ! CHG )
  CHG = exact_cast< BinaryKnapsackBlockSbstChange >( chg );
 GroupChange * grp = nullptr;
 if( ! CHG ) {
  grp = exact_cast< GroupChange >( chg );
  if( ! grp ) {
   CHG = dynamic_cast< BinaryKnapsackBlockChange * >( chg );
   if( ! CHG )
    grp = dynamic_cast< GroupChange * >( chg );
   }
  }
 if( ! CHG ) {
  if( ! grp )
   throw( std::invalid_argument( "GreedyRelaxationBinaryKnapsackSolver::"
				 "apply: the Change must be a "
				 "BinaryKnapsackBlockChange or a "
				 "GroupChange" ) );
  GroupChange * undo = doUndo ? new GroupChange() : nullptr;
  for( auto sub : grp->sub_Changes() )
   if( auto u = apply( sub , doUndo ) ; u && undo )
    undo->add_front( u );
  return( undo );
  }

 if( ( CHG->type() != BinaryKnapsackBlockChange::eFixX ) &&
     ( CHG->type() != BinaryKnapsackBlockChange::eUnfixX ) )
  return( CHG->apply( f_Block , doUndo ) );  // not an (un)fix: to the Block

 if( f_incremental )
  return( inc_apply( CHG , doUndo ) );

 f_x_valid = false;  // the fixed items change [see sync_x()]
 return( apply_to_mirror( CHG , doUndo ) );

 }  // end( GreedyRelaxationBinaryKnapsackSolver::apply )

/*--------------------------------------------------------------------------*/
/*------------------ METHODS FOR BOUNDING AFTER A CHANGE -------------------*/
/*--------------------------------------------------------------------------*/

BoundCertificate * GreedyRelaxationBinaryKnapsackSolver::get_bound_certificate(
                                                                       void )
{
 if( f_incremental )
  return( nullptr );

 auto cert = new Certificate();
 if( f_Cd < 0 ) {          // empty: the excess of the capacity
  cert->empty = true;
  cert->rho = 0;
  cert->value = - f_Cd;
  }
 else {                    // the multiplier and the Lagrangian value
  cert->empty = false;
  cert->rho = f_fi.orig >= 0 ? n_p[ f_fi.orig ] / n_w[ f_fi.orig ] : 0;
  cert->value = obj;
  }
 return( cert );

 }  // end( GreedyRelaxationBinaryKnapsackSolver::get_bound_certificate )

/*--------------------------------------------------------------------------*/

bool GreedyRelaxationBinaryKnapsackSolver::prepare_bound_shift( void )
{
 f_shift_valid = false;
 v_shift.clear();
 if( f_incremental )      // the branching Changes carry the old fill
  return( false );

 // the raw mirror is that of the last compute() until the queued
 // Modification are taken in: keep what is needed of it, take them in, and
 // compare; the flags update_instance() sets make the next compute() work
 // on the new data
 const auto P = v_P;
 const auto W = v_W;
 const auto I = v_I;
 const double Cap = f_Cap;
 const bool sense = f_sense;
 update_instance();

 if( ( f_sense != sense ) || ( v_I != I ) || ( P.size() != v_P.size() ) )
  return( false );
 const double sg = f_sense ? 1 : -1;
 for( Index i = 0 ; i < f_N ; ++i )
  if( ( v_P[ i ] != P[ i ] ) || ( v_W[ i ] != W[ i ] ) )
   v_shift.push_back( { i , sg * P[ i ] , W[ i ] , sg * v_P[ i ] ,
                        v_W[ i ] } );
 f_shift_dC = f_Cap - Cap;
 f_shift_valid = true;
 return( true );

 }  // end( GreedyRelaxationBinaryKnapsackSolver::prepare_bound_shift )

/*--------------------------------------------------------------------------*/

Solver::OFValue GreedyRelaxationBinaryKnapsackSolver::shifted_bound(
                                    OFValue bound , BoundCertificate * cert )
{
 const double NaN = std::numeric_limits< double >::quiet_NaN();
 if( ! f_shift_valid )
  return( NaN );
 auto crt = dynamic_cast< Certificate * >( cert );

 // the box of item i at the current node, v_fxd: 0 = [ 0 , 1 ], 1 = { 0 },
 // 2 = { 1 }; the maximum and the minimum of a x_i over it
 const auto hi = [ this ]( Index i ) {
  return( v_fxd[ i ] == 1 ? 0.0 : 1.0 );
  };
 const auto lo = [ this ]( Index i ) {
  return( v_fxd[ i ] == 2 ? 1.0 : 0.0 );
  };
 const auto bmax = [ & ]( Index i , double a ) {
  return( a > 0 ? a * hi( i ) : a * lo( i ) );
  };
 const auto bmin = [ & ]( Index i , double a ) {
  return( a < 0 ? a * hi( i ) : a * lo( i ) );
  };

 // whether the region of the node may grow: x >= 0, so only a larger
 // capacity or a smaller weight of an item not fixed to 0 can make it
 bool grows = f_shift_dC > 0;
 for( const auto & c : v_shift )
  if( ( c.w1 < c.w0 ) && ( v_fxd[ c.i ] != 1 ) ) {
   grows = true;
   break;
   }

 // everything in the maximization sense from here on
 const double U = f_sense ? bound : - bound;
 const auto out = [ this ]( double u ) { return( f_sense ? u : - u ); };

 if( U == - Inf< double >() ) {      // the node is empty
  if( crt && crt->empty ) {
   double g = crt->value - f_shift_dC;
   for( const auto & c : v_shift )
    g += bmin( c.i , c.w1 ) - bmin( c.i , c.w0 );
   if( g > 1e-9 * std::max( 1.0 , std::abs( f_Cap ) ) ) {
    crt->value = g;
    return( bound );
    }
   return( NaN );
   }
  return( grows ? NaN : bound );
  }

 if( U == Inf< double >() )           // no bound: still none
  return( bound );

 double best = NaN;
 if( ! grows ) {                      // the bound of the node, shifted
  best = U;
  for( const auto & c : v_shift )
   best += bmax( c.i , c.p1 - c.p0 );
  }
 if( crt && ( ! crt->empty ) ) {      // the Lagrangian value, updated
  const double rho = crt->rho;
  double L = crt->value + rho * f_shift_dC;
  for( const auto & c : v_shift )
   L += bmax( c.i , c.p1 - rho * c.w1 ) - bmax( c.i , c.p0 - rho * c.w0 );
  crt->value = L;
  if( std::isnan( best ) || ( L < best ) )
   best = L;
  }
 return( std::isnan( best ) ? NaN : out( best ) );

 }  // end( GreedyRelaxationBinaryKnapsackSolver::shifted_bound )

/*--------------------------------------------------------------------------*/
/*--------------------------- PROTECTED METHODS ----------------------------*/
/*--------------------------------------------------------------------------*/

void GreedyRelaxationBinaryKnapsackSolver::sync_x( void )
{
 if( f_x_valid )
  return;

 if( ! f_incremental ) {  // the fill of fractional_relaxation()
  if( f_norm_valid && f_ord_valid ) {
   follow_fixings();
   fractional_x();
   }
  f_x_valid = true;
  return;
  }

 // the items before the critical one in the efficiency order are taken,
 // those after it are not, the critical one is taken by f_ci_val; the
 // fixed items keep the value v_ix has for them
 double xval = 1;
 for( Index i : v_sorted ) {
  if( v_skip[ i ] ) {
   if( i == f_ci )
    xval = 0;
   continue;
   }
  if( i == f_ci ) {
   v_ix[ i ] = v_icomp[ i ] ? 1 - f_ci_val : f_ci_val;
   xval = 0;
   }
  else
   v_ix[ i ] = v_icomp[ i ] ? 1 - xval : xval;
  }

 f_x = v_ix;
 f_x_valid = true;

 }  // end( GreedyRelaxationBinaryKnapsackSolver::sync_x )

/*--------------------------------------------------------------------------*/
/*--------------------------- PRIVATE METHODS ------------------------------*/
/*--------------------------------------------------------------------------*/

void GreedyRelaxationBinaryKnapsackSolver::inc_initialize( void )
{
 // the data in the maximization sense; a free item with negative weight
 // and profit is complemented, a fixed one is not
 v_ip.resize( f_N );
 v_iw.resize( f_N );
 v_icomp.assign( f_N , false );
 for( Index i = 0 ; i < f_N ; ++i ) {
  v_ip[ i ] = f_sense ? v_P[ i ] : - v_P[ i ];
  v_iw[ i ] = v_W[ i ];
  if( ( ! v_fxd[ i ] ) && ( v_iw[ i ] < 0 ) && ( v_ip[ i ] < 0 ) ) {
   v_ip[ i ] = - v_ip[ i ];
   v_iw[ i ] = - v_iw[ i ];
   v_icomp[ i ] = true;
   }
  }

 // sort the items by nonincreasing profit / weight ratio; an item of weight
 // 0 has ratio + or - infinity (0 for a null profit), so that the
 // comparison is a strict weak ordering
 const auto ratio = [ this ]( Index i ) {
  if( v_iw[ i ] != 0 )
   return( v_ip[ i ] / v_iw[ i ] );
  return( v_ip[ i ] > 0 ? Inf< double >()
	                : ( v_ip[ i ] < 0 ? - Inf< double >() : 0.0 ) );
  };
 v_sorted.resize( f_N );
 v_sorted_pos.resize( f_N );
 std::iota( v_sorted.begin() , v_sorted.end() , 0 );
 std::sort( v_sorted.begin() , v_sorted.end() , [ & ]( Index a , Index b ) {
  return( ratio( a ) > ratio( b ) );
  } );
 for( Index i = 0 ; i < f_N ; ++i )
  v_sorted_pos[ v_sorted[ i ] ] = i;

 f_ci = f_N ? v_sorted.front() : 0;
 f_ssi = 0;
 f_iP = 0;
 f_free_cap = f_Cap;
 v_ix.assign( f_N , 0 );
 v_skip.assign( f_N , false );
 v_settled.assign( f_N , 0 );

 for( Index i = 0 ; i < f_N ; ++i ) {
  if( v_fxd[ i ] == 1 ) {         // fixed to 0
   v_ix[ i ] = 0;
   v_skip[ i ] = true;
   continue;
   }

  if( v_fxd[ i ] == 2 ) {         // fixed to 1
   v_ix[ i ] = 1;
   v_skip[ i ] = true;
   f_iP += v_ip[ i ];
   f_free_cap -= v_iw[ i ];
   continue;
   }

  if( ( v_iw[ i ] >= 0 ) && ( v_ip[ i ] <= 0 ) ) {  // never convenient
   v_ix[ i ] = 0;
   v_skip[ i ] = true;
   v_settled[ i ] = 1;
   }
  else
   if( ( v_iw[ i ] <= 0 ) && ( v_ip[ i ] >= 0 ) ) {  // always convenient
    v_ix[ i ] = 1;
    v_skip[ i ] = true;
    v_settled[ i ] = 2;
    f_free_cap -= v_iw[ i ];
    f_iP += v_ip[ i ];
    }
   else
    if( v_icomp[ i ] ) {  // complemented: tentatively taken
     f_free_cap += v_iw[ i ];
     f_iP -= v_ip[ i ];
     }
  }

 // an item heavier than the residual capacity is not dropped: the
 // continuous relaxation may take a fraction of it, as the critical item

 f_iC = f_free_cap;
 f_fix_P = f_iP;
 f_x_valid = false;
 ++f_inc_epoch;          // the states carried by the Changes are older

 }  // end( GreedyRelaxationBinaryKnapsackSolver::inc_initialize )

/*--------------------------------------------------------------------------*/

int GreedyRelaxationBinaryKnapsackSolver::inc_compute( void )
{
 // any Modification makes the greedy fill start again from the data
 if( update_instance() || ( ! f_inc_valid ) ) {
  obj = - Inf< double >();
  inc_initialize();
  f_inc_valid = true;
  }

 f_x_valid = false;

 // the fixed items alone exceed the capacity: the problem is empty
 if( f_free_cap < 0 )
  return( kInfeasible );

 // solve the continuous knapsack, resuming from f_ssi; f_iC and f_iP are
 // kept up to date by apply()
 f_ci_val = 1;  // value of the critical item
 f_to_end = true;
 for( Index j = f_ssi ; j < f_N ; ++j ) {
  const Index i = v_sorted[ j ];
  if( v_skip[ i ] )
   continue;
  if( f_iC - v_iw[ i ] < 0 ) {
   f_ci = i;
   f_to_end = false;
   f_ci_val = f_iC / v_iw[ i ];
   f_ssi = j;
   break;
   }
  f_iC -= v_iw[ i ];
  f_iP += v_ip[ i ];
  }

 // with every free item in the fill none is left to resume from, so that
 // a compute() with no Change in between adds none of them again
 if( f_to_end ) {
  f_ci = f_N ? v_sorted.back() : 0;
  f_ssi = f_N;
  }

 obj = f_iP + ( ( f_ci_val == 0 ) || ( f_ci_val == 1 ) ? 0
		: v_ip[ f_ci ] * f_ci_val );

 // the critical item, as fractional_relaxation() describes it
 if( f_to_end || ( ! f_N ) )
  f_fi = FracInfo{ -1 , 1 , false , false , 0 , 0 };
 else
  f_fi = FracInfo{ int( f_ci ) ,
		   v_icomp[ f_ci ] ? 1 - f_ci_val : f_ci_val ,
		   ! v_I[ f_ci ] , bool( v_icomp[ f_ci ] ) ,
		   v_ip[ f_ci ] , f_ci_val };

 return( kOK );

 }  // end( GreedyRelaxationBinaryKnapsackSolver::inc_compute )

/*--------------------------------------------------------------------------*/

inline Change * GreedyRelaxationBinaryKnapsackSolver::inc_step(
  BinaryKnapsackBlockRngdChange * chg )
{
 // a Change of one item carrying the state of the current data, as those
 // of a branching do [see inc_branch()], on the fill of the current data:
 // the item is (un)fixed with no change to the fill, and the state is set
 if( update_instance() )  // inc_apply() starts the fill again
  f_inc_valid = false;
 const auto & data = chg->data();
 const auto [ first , last ] = chg->rng();
 if( ( ! f_inc_valid ) || ( last != first + 1 ) || ( data.size() != 5 ) ||
     ( data.back() != double( f_inc_epoch ) ) )
  return( inc_apply( chg , false ) );

 f_x_valid = false;
 if( chg->type() == BinaryKnapsackBlockChange::eFixX )
  inc_fix_item( first , data[ 0 ] , false );
 else
  inc_unfix_item( first , data[ 0 ] );
 f_ssi = Index( data[ 1 ] );
 f_iC = data[ 2 ];
 f_iP = data[ 3 ];
 return( nullptr );

 }  // end( GreedyRelaxationBinaryKnapsackSolver::inc_step )

/*--------------------------------------------------------------------------*/

inline Change * GreedyRelaxationBinaryKnapsackSolver::inc_apply(
				  BinaryKnapsackBlockChange * chg ,
				  bool doUndo )
{
 // the fixings apply to the greedy fill of the current data
 if( update_instance() || ( ! f_inc_valid ) ) {
  inc_initialize();
  f_inc_valid = true;
  }

 f_x_valid = false;

 // the items of a Range or of a Subset are read in place, with no virtual
 // call for each item, those of any other Change through item()
 if( const auto rngd = exact_cast< BinaryKnapsackBlockRngdChange >( chg ) ) {
  const Index first = rngd->rng().first;
  return( inc_apply_items(
    chg , rngd->rng().second - first ,
    [ first ]( Index h ) { return( first + h ); } , doUndo ) );
  }
 if( const auto sbst = exact_cast< BinaryKnapsackBlockSbstChange >( chg ) ) {
  const auto & nms = sbst->nms();
  return( inc_apply_items(
    chg , Index( nms.size() ) , [ &nms ]( Index h ) { return( nms[ h ] ); } ,
    doUndo ) );
  }
 return( inc_apply_items(
   chg , chg->num_items() , [ chg ]( Index h ) { return( chg->item( h ) ); } ,
   doUndo ) );

 }  // end( GreedyRelaxationBinaryKnapsackSolver::inc_apply )

/*--------------------------------------------------------------------------*/

template< class Item >
Change * GreedyRelaxationBinaryKnapsackSolver::inc_apply_items(
  BinaryKnapsackBlockChange * chg , Index n , Item item , bool doUndo )
{
 // the data of the Change, the first n of which are the values of the items
 const auto type = chg->type();
 const auto & data = chg->data();
 if( data.size() < n )
  throw( std::invalid_argument( "GreedyRelaxationBinaryKnapsackSolver::"
				"inc_apply: fewer data than items" ) );

 // the (fixing) Change of a branching carries in its last four positions
 // the state of the child [see branch()], and its (unfixing) undo that of
 // the parent: the position from which compute() resumes, the residual
 // capacity and the profit, and the epoch of the data they were computed
 // on; the whole state is set, after the items have been (un)fixed with no
 // change to the fill, so that the Change can be applied after any other
 // Change, not only after the compute() of the parent (say, by a worker
 // re-applying the path to a node), but only if it is of the current data:
 // a state of before a Modification is not, and the fill is then started
 // again from the first item, out of the fixed items alone, as it is after
 // any Change that does not carry a current state
 const bool fixing = ( type == BinaryKnapsackBlockChange::eFixX );
 const bool current =
   ( n + 4 == data.size() ) && ( data.back() == double( f_inc_epoch ) );

 // the undo Change, of the same kind, which carries the state of the parent
 // if this is a fixing, so that undoing it brings the parent back
 Change * undo = doUndo ? inc_undo( chg , n , fixing ) : nullptr;

 if( fixing )
  for( Index h = 0 ; h < n ; ++h )
   inc_fix_item( item( h ) , data[ h ] , ! current );
 else
  for( Index h = 0 ; h < n ; ++h )
   inc_unfix_item( item( h ) , data[ h ] );

 if( current ) {  // the child of a branching, or the parent
  f_ssi = Index( data[ n ] );
  f_iC = data[ n + 1 ];
  f_iP = data[ n + 2 ];
  }
 else {  // no state of the current data: fill again
  f_ssi = 0;
  f_iC = f_free_cap;
  f_iP = f_fix_P;
  }

 return( undo );

 }  // end( GreedyRelaxationBinaryKnapsackSolver::inc_apply_items )

/*--------------------------------------------------------------------------*/

Change * GreedyRelaxationBinaryKnapsackSolver::inc_undo(
  BinaryKnapsackBlockChange * chg , Index n , bool fixing )
{
 const auto & data = chg->data();
 const auto utype = fixing ? BinaryKnapsackBlockChange::eUnfixX
			   : BinaryKnapsackBlockChange::eFixX;
 std::vector< double > udata;
 udata.reserve( n + 4 );
 udata.assign( data.begin() , data.begin() + n );
 if( fixing )
  udata.insert( udata.end() ,
		{ double( f_ssi ) , f_iC , f_iP , double( f_inc_epoch ) } );

 auto rngd = exact_cast< BinaryKnapsackBlockRngdChange >( chg );
 auto sbst =
   rngd ? nullptr : exact_cast< BinaryKnapsackBlockSbstChange >( chg );
 if( ( ! rngd ) && ( ! sbst ) ) {
  rngd = dynamic_cast< BinaryKnapsackBlockRngdChange * >( chg );
  if( ! rngd )
   sbst = dynamic_cast< BinaryKnapsackBlockSbstChange * >( chg );
  }
 if( rngd )
  return( new BinaryKnapsackBlockRngdChange( utype , std::move( udata ) ,
					      Block::Range( rngd->rng() ) ) );
 if( sbst )
  return( new BinaryKnapsackBlockSbstChange( utype , std::move( udata ) ,
					      Block::Subset( sbst->nms() ) ) );
 throw( std::invalid_argument( "GreedyRelaxationBinaryKnapsackSolver::"
			       "inc_apply: the Change is neither a Subset "
			       "nor a Range one" ) );

 }  // end( GreedyRelaxationBinaryKnapsackSolver::inc_undo )

/*--------------------------------------------------------------------------*/

std::vector< Change * > GreedyRelaxationBinaryKnapsackSolver::inc_branch(
								       void )
{
 // the data of each child are the value the critical item is fixed to (in
 // the space of the Block, which for a complemented item is the opposite of
 // that of the fill), the position from which compute() resumes, the
 // residual capacity after the fixing, the profit of the child and the
 // epoch of the data, the last four being what apply() takes as the state
 // of the child
 const double epoch = double( f_inc_epoch );
 const double take = v_icomp[ f_ci ] ? 0.0 : 1.0;  // the item in the fill
 const double leave = 1.0 - take;                   // the item out of it

 // the bounds of Martello and Toth of the children, in the normalized
 // maximization sense [see intBranchBound]: the efficiency of the last item
 // taken before the critical one, and of the first free one after it
 double up_take = - Inf< double >();
 double up_leave = f_iP;
 const bool bounds = f_branch_bound && ( ! f_to_end ) && f_N;
 if( bounds ) {
  for( Index j = f_ssi ; j-- > 0 ; ) {
   const Index i = v_sorted[ j ];
   if( ( ! v_skip[ i ] ) && ( v_iw[ i ] > 0 ) ) {
    up_take = f_iP + v_ip[ f_ci ] -
              ( v_iw[ f_ci ] - f_iC ) * ( v_ip[ i ] / v_iw[ i ] );
    break;
    }
   }
  for( Index j = f_ssi + 1 ; j < f_N ; ++j ) {
   const Index i = v_sorted[ j ];
   if( ( ! v_skip[ i ] ) && ( v_iw[ i ] > 0 ) ) {
    up_leave += f_iC * ( v_ip[ i ] / v_iw[ i ] );
    break;
    }
   }
  }
 // in the sense of the Block
 auto sensed = [ this ]( double up ) { return( f_sense ? up : - up ); };

 // leaving out the child that takes the critical item, empty under the
 // current data, is a reduction valid for these data only: it is not done
 // when the tree is retained across changes of the data [see
 // GlobalInformation::str_LocalFixingAllowed]
 if( local_fixing_allowed() && ( f_free_cap - v_iw[ f_ci ] < 0 ) ) {
  std::vector< Change * > branches( 1 );
  branches[ 0 ] = new BinaryKnapsackBlockRngdChange(
			   BinaryKnapsackBlockChange::eFixX ,
			   std::vector< double >{ leave , double( f_ssi ) ,
						  f_iC , f_iP , epoch } ,
			   std::make_pair( f_ci , f_ci + 1 ) );
  if( bounds )
   f_bounds = { sensed( up_leave ) };
  return( branches );
  }

 // the child that takes the critical item, which does not fit, gives back
 // the items before it, from the last, until the capacity is enough, and
 // resumes from the last one given back [see inc_fix_item()]
 Index ssi = f_ssi;
 double iC = f_iC - v_iw[ f_ci ];
 double iP = f_iP + v_ip[ f_ci ];
 if( iC < 0 )
  for( int j = int( v_sorted_pos[ f_ci ] ) ; j >= 0 ; --j ) {
   const Index z = v_sorted[ j ];
   if( v_skip[ z ] || ( z == f_ci ) )
    continue;
   iP -= v_ip[ z ];
   iC += v_iw[ z ];
   if( iC >= 0 ) {
    ssi = j;
    break;
    }
   }

 std::vector< Change * > branches( 2 );
 branches[ 0 ] = new BinaryKnapsackBlockRngdChange(
   BinaryKnapsackBlockChange::eFixX ,
   std::vector< double >{ take , double( ssi ) , iC , iP , epoch } ,
   std::make_pair( f_ci , f_ci + 1 ) );
 branches[ 1 ] = new BinaryKnapsackBlockRngdChange(
			   BinaryKnapsackBlockChange::eFixX ,
			   std::vector< double >{ leave , double( f_ssi ) ,
						  f_iC , f_iP , epoch } ,
			   std::make_pair( f_ci , f_ci + 1 ) );
 if( bounds )
  f_bounds = { sensed( up_take ) , sensed( up_leave ) };
 return( branches );

 }  // end( GreedyRelaxationBinaryKnapsackSolver::inc_branch )

/*--------------------------------------------------------------------------*/

bool GreedyRelaxationBinaryKnapsackSolver::local_fixing_allowed( void )
{
 if( ( ! f_lfa_cell ) && f_global_information ) {
  auto cells = f_global_information->get_from_Universe<
                std::atomic< bool > >( GlobalInformation::str_AtomicFlags );
  if( cells && cells->contains( GlobalInformation::str_LocalFixingAllowed ) ) {
   f_lfa_cell = &( ( *cells )[ GlobalInformation::str_LocalFixingAllowed ] );
   f_lfa_cells = std::move( cells );
   }
  }

 return( f_lfa_cell ? f_lfa_cell->load() : true );

 }  // end( GreedyRelaxationBinaryKnapsackSolver::local_fixing_allowed )

/*--------------------------------------------------------------------------*/

bool GreedyRelaxationBinaryKnapsackSolver::incumbent( double & value )
{
 if( ( ! f_inc_cell ) && f_global_information ) {
  auto cells = f_global_information->get_from_Universe<
                std::atomic< double > >(
                 GlobalInformation::str_AtomicScalars );
  if( cells && cells->contains( GlobalInformation::str_Incumbent ) ) {
   f_inc_cell = &( ( *cells )[ GlobalInformation::str_Incumbent ] );
   f_inc_cells = std::move( cells );
   }
  }

 if( ! f_inc_cell )
  return( false );
 value = f_inc_cell->load();
 return( std::isfinite( value ) );

 }  // end( GreedyRelaxationBinaryKnapsackSolver::incumbent )

/*--------------------------------------------------------------------------*/

inline void GreedyRelaxationBinaryKnapsackSolver::inc_unfix_item( Index i ,
							   double x )
{
 const double value = v_icomp[ i ] ? 1 - x : x;  // in the space of the fill
 v_skip[ i ] = false;
 f_free_cap += value * v_iw[ i ];
 f_fix_P -= value * v_ip[ i ];
 // an item settled by its signs goes back where they put it
 if( v_settled[ i ] ) {
  v_skip[ i ] = true;
  v_ix[ i ] = v_settled[ i ] == 2 ? 1 : 0;
  if( v_settled[ i ] == 2 ) {
   f_free_cap -= v_iw[ i ];
   f_fix_P += v_ip[ i ];
   }
  }
 f_ssi = std::min( f_ssi , v_sorted_pos[ i ] );

 }  // end( GreedyRelaxationBinaryKnapsackSolver::inc_unfix_item )

/*--------------------------------------------------------------------------*/

inline void GreedyRelaxationBinaryKnapsackSolver::inc_fix_item( Index i ,
								double x ,
								bool fill )
{
 if( ( x != 0 ) && ( x != 1 ) )
  throw( std::invalid_argument( "GreedyRelaxationBinaryKnapsackSolver::"
				"inc_fix_item: the value of a fixing must "
				"be 0 or 1" ) );
 const double value = v_icomp[ i ] ? 1 - x : x;  // in the space of the fill

 // an item settled by its signs (which a Change of a tree retained across
 // a Modification may fix) leaves where they put it first
 if( v_skip[ i ] && ( v_settled[ i ] == 2 ) ) {
  f_free_cap += v_iw[ i ];
  f_fix_P -= v_ip[ i ];
  }
 v_ix[ i ] = x;
 f_free_cap -= value * v_iw[ i ];
 f_fix_P += value * v_ip[ i ];
 v_skip[ i ] = true;
 f_ci = i;
 if( ! fill )
  return;
 const Index pos = v_sorted_pos[ i ];

 // takes out of the greedy fill the free items from position a to b
 auto take_out = [ & ]( Index a , Index b ) {
  for( Index j = a ; j <= b ; ++j ) {
   const Index z = v_sorted[ j ];
   if( v_skip[ z ] )
    continue;
   f_iP -= v_ip[ z ];
   f_iC += v_iw[ z ];
   }
  };

 if( ( value == 1 ) && ( f_iC < 0 ) ) {
  // the fixing to 1 leaves too little capacity: go back to the first item
  // from which the capacity is enough, and resume the search from there
  for( int j = int( pos ) ; j >= 0 ; --j ) {
   const Index z = v_sorted[ j ];
   if( v_skip[ z ] )
    continue;
   f_iP -= v_ip[ z ];
   f_iC += v_iw[ z ];
   if( f_iC >= 0 ) {
    f_ssi = j;
    break;
    }
   }
  }
 else
  if( f_ssi > pos )  // the item is before: resume from it
   f_ssi = pos;
  else
   if( ( value == 1 ) || ( f_ssi < pos ) )
    take_out( f_ssi , pos );

 }  // end( GreedyRelaxationBinaryKnapsackSolver::inc_fix_item )

/*--------------------------------------------------------------------------*/
/*----------- End File GreedyRelaxationBinaryKnapsackSolver.cpp ------------*/
/*--------------------------------------------------------------------------*/
