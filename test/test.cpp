/*--------------------------------------------------------------------------*/
/*---------------------------- File test.cpp -------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Unit test of BinaryKnapsackBlock and of the Solver of its module, on
 * instances built in memory and needing nothing but the core.
 *
 * The problem encoded by a BinaryKnapsackBlock is
 *
 *     max ( or min ) sum_i P_i x_i   s.t.   sum_i W_i x_i <= C ,
 *                                           x_i in { 0 , 1 } ( or [ 0 , 1 ] )
 *
 * with no restriction on the signs of W, P and C, some of the x possibly
 * fixed. The instances are small enough for the optimum to be found by
 * enumerating the 0-1 items, the continuous ones being filled greedily by
 * efficiency for each assignment of the others (which is the exact optimum
 * of the continuous part), and the same enumeration with every item
 * continuous gives the continuous relaxation.
 *
 * Every exact Solver of the module (DPBinaryKnapsackSolver, also with the
 * reoptimization on, CoreDPBinaryKnapsackSolver with all its reoptimization
 * on, and RECORDBinaryKnapsackSolver and COMBOBinaryKnapsackSolver the same
 * way when the build has them) has to find that optimum, with a Solution
 * feasible and worth it, or say that there is none; the relaxation Solver
 * (GreedyRelaxationBinaryKnapsackSolver and its incremental variant) have to
 * find the value of the relaxation, a bound on the right side of the optimum
 * and a feasible rounded Solution worth the other bound. The cases are the
 * corners of the data (capacity 0, no item fitting, every item fitting,
 * items of weight 0, negative data, no item at all), the fixings, the two
 * senses, a sequence of changes on one Block with every Solver attached,
 * what each physical Modification says it changes [see
 * Modification::changes()], the same changes made through the abstract
 * representation, the netCDF round
 * trip, the abstract representation itself, the feasibility check with its
 * tolerances and a relaxed constraint, the R3 copy, the conditional bounds
 * of the Block, the restart of DPBinaryKnapsackSolver when the residual
 * capacity grows, the branching of the relaxation Solver, the exact Solver
 * running at once in several threads, each on a Block of its own, and the
 * lock of the Block in compute() of the Solver of the module (waiting for a
 * lock of another thread, kBlockLocked under one of another owner of the
 * same thread, going on under the lent identity of the Solver, the mutex of
 * the Solver given back by an exception).
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 */
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <functional>
#include <iostream>
#include <latch>
#include <map>
#include <memory>
#include <random>
#include <string>
#include <thread>
#include <vector>

#include "BinaryKnapsackBlock.h"
#include "BlockSolverConfig.h"
#include "CoreDPBinaryKnapsackSolver.h"
#include "DPBinaryKnapsackSolver.h"
#include "FakeSolver.h"
#include "GreedyRelaxationBinaryKnapsackSolver.h"

// assert() checks in every build type, the Release one included, as the
// TestAssert.h of the core does: it comes after every header of the library,
// which has to be read as the library was compiled
#undef NDEBUG
#include <cassert>

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*------------------------------- DATA -------------------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

using Index = Block::Index;
using dVec = std::vector< double >;

const double tol = 1e-7;   // relative accuracy asked of the values

int failures = 0;          // number of checks that failed

/// records the outcome of a check, printing it if it failed

bool check( bool ok , const std::string & what )
{
 if( ! ok ) {
  std::cout << "  KO: " << what << std::endl;
  ++failures;
  }
 return( ok );
 }

bool close( double a , double b )
{
 if( std::isinf( a ) || std::isinf( b ) )
  return( a == b );
 return( std::abs( a - b ) <= tol * std::max( 1.0 , std::abs( b ) ) );
 }

std::string str( double v ) { return( std::to_string( v ) ); }

/*--------------------------------------------------------------------------*/
/// the data of one instance, as the BinaryKnapsackBlock holds it

struct Inst {
 double C = 0;
 dVec W , P;
 std::vector< bool > I;              // true for a 0-1 item
 std::vector< unsigned char > fxd;   // 0 free, 1 fixed to 0, 2 fixed to 1
 bool max = true;

 Index n( void ) const { return( W.size() ); }
 };

/// the data of the Block, read back from it

Inst read( const BinaryKnapsackBlock & b )
{
 Inst in;
 in.C = b.get_Capacity();
 in.W = b.get_Weights();
 in.P = b.get_Profits();
 in.I = b.get_Integrality();
 in.fxd = b.get_fxd();
 in.max = ( b.get_objective_sense() == Objective::eMax );
 return( in );
 }

/*--------------------------------------------------------------------------*/
/// the optimum of the instance, - INF (in the max sense) if it is empty
/** The 0-1 free items are enumerated; for each assignment the continuous free
 * items are taken by the greedy fill of the residual capacity, once the
 * sign-trivial ones are settled and the ones with negative weight and profit
 * are complemented, which is the optimum of the continuous part. With
 * \p relax every item is continuous. The value is in the max sense, the
 * profits being changed in sign for a min problem. */

double opt_max( const Inst & in , bool relax = false )
{
 const Index n = in.n();
 std::vector< Index > bin;
 std::vector< Index > cnt;
 double C0 = in.C , P0 = 0;
 auto p = [ & ]( Index i ) { return( in.max ? in.P[ i ] : - in.P[ i ] ); };

 for( Index i = 0 ; i < n ; ++i ) {
  const unsigned char f = i < in.fxd.size() ? in.fxd[ i ] : 0;
  if( f == 1 )
   continue;
  if( f == 2 ) {
   C0 -= in.W[ i ];
   P0 += p( i );
   continue;
   }
  if( in.I[ i ] && ( ! relax ) )
   bin.push_back( i );
  else
   cnt.push_back( i );
  }

 // the continuous part: settle and complement, then the candidates
 double Cc = 0 , Pc = 0;
 std::vector< std::pair< double , double > > cand;   // ( w , p ) , both > 0
 for( auto i : cnt ) {
  const double w = in.W[ i ] , pi = p( i );
  if( ( w <= 0 ) && ( pi >= 0 ) ) { Cc -= w; Pc += pi; continue; }
  if( ( w >= 0 ) && ( pi <= 0 ) ) continue;
  if( w < 0 ) {   // and pi < 0: taken, its complement is the candidate
   Cc -= w; Pc += pi;
   cand.emplace_back( - w , - pi );
   }
  else
   cand.emplace_back( w , pi );
  }
 std::sort( cand.begin() , cand.end() , []( auto & a , auto & b ) {
  return( a.second * b.first > b.second * a.first ); } );

 double best = - INFINITY;
 const Index nb = bin.size();
 for( unsigned long mask = 0 ; mask < ( 1UL << nb ) ; ++mask ) {
  double R = C0 + Cc , V = P0 + Pc;
  for( Index k = 0 ; k < nb ; ++k )
   if( mask & ( 1UL << k ) ) {
    R -= in.W[ bin[ k ] ];
    V += p( bin[ k ] );
    }
  if( R < 0 )
   continue;
  for( auto & [ w , pi ] : cand ) {
   if( R <= 0 )
    break;
   const double t = std::min( 1.0 , R / w );
   V += t * pi;
   R -= t * w;
   }
  best = std::max( best , V );
  }
 return( best );
 }

/// the optimum in the sense of the instance, NaN if it is empty

double optimum( const Inst & in , bool relax = false )
{
 const double v = opt_max( in , relax );
 if( std::isinf( v ) )
  return( NAN );
 return( in.max ? v : - v );
 }

/// the value of a solution, and whether it is feasible up to the tolerance

std::pair< double , bool > evaluate( const Inst & in , const dVec & x )
{
 if( x.size() != in.n() )
  return( std::make_pair( NAN , false ) );
 double v = 0 , w = 0;
 bool ok = true;
 for( Index i = 0 ; i < in.n() ; ++i ) {
  if( ( x[ i ] < - tol ) || ( x[ i ] > 1 + tol ) )
   ok = false;
  if( in.I[ i ] && ( std::abs( x[ i ] - std::round( x[ i ] ) ) > tol ) )
   ok = false;
  const unsigned char f = i < in.fxd.size() ? in.fxd[ i ] : 0;
  if( ( ( f == 1 ) && ( std::abs( x[ i ] ) > tol ) ) ||
      ( ( f == 2 ) && ( std::abs( x[ i ] - 1 ) > tol ) ) )
   ok = false;
  v += in.P[ i ] * x[ i ];
  w += in.W[ i ] * x[ i ];
  }
 if( w > in.C + tol * std::max( 1.0 , std::abs( in.C ) ) )
  ok = false;
 return( std::make_pair( v , ok ) );
 }

/*--------------------------------------------------------------------------*/
/// the Solver of the module, as the BlockSolverConfig files attach them

struct Slv {
 std::string name;
 Solver * s;
 bool exact;
 };

/// a BlockSolverConfig file of the test directory, read only once

BlockSolverConfig * bsc( const std::string & file )
{
 static std::map< std::string , std::unique_ptr< BlockSolverConfig > > m;
 auto & c = m[ file ];
 if( ! c ) {
  c.reset( dynamic_cast< BlockSolverConfig * >(
				     Configuration::deserialize( file ) ) );
  if( ! c )
   throw( std::invalid_argument( "bsc: cannot read " + file ) );
  }
 return( c.get() );
 }

/// the Solver registered to the Block, the relaxation ones not exact

std::vector< Slv > registered( Block * b )
{
 std::vector< Slv > v;
 for( auto s : b->get_registered_solvers() )
  v.push_back( { s->classname() + " " + std::to_string( v.size() + 1 ) , s ,
		 ! dynamic_cast< RelaxationSolver * >( s ) } );
 return( v );
 }

/// every Solver of the module, registered to the Block
/** BSPar-relax.txt holds the Solver that need no integer weights,
 * BSPar-exact.txt those that do, and BSPar-RECORD.txt and BSPar-COMBO.txt
 * the external Solver, applied only if their sources were given. */

std::vector< Slv > attach( BinaryKnapsackBlock * b , bool integer = true )
{
 bsc( "BSPar-relax.txt" )->apply( b );
 if( integer ) {
  bsc( "BSPar-exact.txt" )->apply( b );
  for( std::string x : { "RECORD" , "COMBO" } )
   if( Solver::has_Solver( x + "BinaryKnapsackSolver" ) )
    bsc( "BSPar-" + x + ".txt" )->apply( b );
  }
 return( registered( b ) );
 }

/// a Block holding the instance

BinaryKnapsackBlock * build( const Inst & in )
{
 auto b = new BinaryKnapsackBlock();
 b->load( in.n() , in.C , in.W , in.P , in.I , in.fxd );
 if( ! in.max )
  b->set_objective_sense( false );
 return( b );
 }

/*--------------------------------------------------------------------------*/
/// solves with every Solver and checks each against the enumeration

void solve_all( BinaryKnapsackBlock * b , std::vector< Slv > & slv ,
                const std::string & label )
{
 const Inst in = read( *b );
 const double opt = optimum( in );
 const double rel = optimum( in , true );
 const bool empty = std::isnan( opt );
 const std::string at = label + ", optimum " + str( opt );

 // the Block has to know whether it is empty, and its conditional bounds
 // have to hold on the two sides of the optimum
 check( b->is_empty() == empty , at + ": is_empty() says " +
        std::to_string( b->is_empty() ) );
 if( ! empty ) {
  const double lb = b->get_valid_lower_bound( true );
  const double ub = b->get_valid_upper_bound( true );
  check( lb <= opt + tol * std::max( 1.0 , std::abs( opt ) ) ,
         at + ": the lower bound of the Block is " + str( lb ) );
  check( ub >= opt - tol * std::max( 1.0 , std::abs( opt ) ) ,
         at + ": the upper bound of the Block is " + str( ub ) );
  }

 for( auto & sl : slv ) {
  const std::string who = at + ", " + sl.name;
  int status;
  try {
   status = sl.s->compute( false );
   }
  catch( std::exception & e ) {
   check( false , who + ": compute() throws " + e.what() );
   continue;
   }

  if( empty ) {
   check( status == Solver::kInfeasible , who + ": the instance is empty, "
          "status " + std::to_string( status ) );
   continue;
   }
  if( ! check( status == Solver::kOK , who + ": status " +
               std::to_string( status ) ) )
   continue;

  const double value = sl.s->get_var_value();
  const double lb = sl.s->get_lb();
  const double ub = sl.s->get_ub();

  // a compute() with nothing changed in between gives the same answer, as
  // when a branch-and-bound evaluates the same node twice
  const std::string again = who + ": a second compute()";
  if( check( sl.s->compute( false ) == Solver::kOK , again + " fails" ) ) {
   const double v2 = sl.s->get_var_value();
   check( close( v2 , value ) , again + " is worth " + str( v2 ) );
   }

  if( sl.exact ) {
   check( close( value , opt ) , who + ": value " + str( value ) );
   check( close( lb , opt ) && close( ub , opt ) , who + ": bounds " +
          str( lb ) + " , " + str( ub ) );
   }
  else {
   // the value of the relaxation, and the bounds on the two sides of the
   // optimum, one of them being the value of the rounded solution
   check( close( value , rel ) , who + ": relaxation value " + str( value ) +
          ", not " + str( rel ) );
   const double s = tol * std::max( 1.0 , std::abs( opt ) );
   check( ( lb <= opt + s ) && ( ub >= opt - s ) , who + ": bounds " +
          str( lb ) + " , " + str( ub ) );
   check( in.max ? close( ub , value ) : close( lb , value ) , who +
          ": the bound of the relaxation is not its value" );
   }

  // the Solution: feasible, and worth what the Solver says
  Solution * sol = nullptr;
  if( sl.exact )
   sol = sl.s->get_Solution();
  else
   sol = dynamic_cast< RelaxationSolver * >( sl.s )->get_true_solution();
  auto ks = dynamic_cast< BinaryKnapsackSolution * >( sol );
  // with no item a Solver of the BinaryKnapsackSolver family has no
  // Solution to give, which it says with nullptr
  if( ( ! ks ) && ( in.n() == 0 ) )
   continue;
  if( check( ks != nullptr , who + ": no BinaryKnapsackSolution" ) ) {
   auto [ v , ok ] = evaluate( in , ks->get_x() );
   check( ok , who + ": the Solution is not feasible" );
   const double bound = in.max ? lb : ub;
   check( close( v , bound ) , who + ": the Solution is worth " + str( v ) +
          ", not " + str( bound ) );
   // the check of the Block agrees, on a solution with no fraction in it
   if( std::all_of( in.I.begin() , in.I.end() ,
		    []( bool i ) { return( i ); } ) )
    check( b->is_sol_feasible( ks ) , who + ": is_sol_feasible() says no" );
   }
  delete sol;
  }
 }

/// a random instance: n items, weights in [ wl , wu ], profits in [ pl , pu ]

Inst random_inst( std::mt19937 & rg , Index n , int wl , int wu ,
                  double pl , double pu , double cfrac , double ffrac ,
                  bool max )
{
 std::uniform_int_distribution< int > uw( wl , wu );
 std::uniform_real_distribution< double > up( pl , pu ) , u01( 0 , 1 );
 Inst in;
 in.max = max;
 double tw = 0;
 for( Index i = 0 ; i < n ; ++i ) {
  in.W.push_back( uw( rg ) );
  in.P.push_back( std::round( 2 * up( rg ) ) / 2 );   // halves: ties happen
  in.I.push_back( u01( rg ) >= cfrac );
  const double f = u01( rg );
  in.fxd.push_back( f < ffrac / 2 ? 1 : ( f < ffrac ? 2 : 0 ) );
  tw += std::abs( in.W.back() );
  }
 in.C = std::round( u01( rg ) * tw / 2 );
 return( in );
 }

/// one Block with every Solver attached, which each instance is loaded into

BinaryKnapsackBlock * shared_block = nullptr;
std::vector< Slv > shared_slv;

/// loads the instance in the shared Block and solves it with every Solver
/** The load() reaches the Solver as an NBModification, which they have to
 * take as a new instance; with \p integer false the instance goes in a Block
 * of its own, with the Solver that do not need integer weights only. */

void run( const Inst & in , const std::string & label , bool integer = true )
{
 if( ! integer ) {
  auto b = build( in );
  auto slv = attach( b , false );
  solve_all( b , slv , label );
  b->unregister_Solvers( true );
  delete b;
  return;
  }

 if( ! shared_block ) {
  shared_block = new BinaryKnapsackBlock();
  shared_slv = attach( shared_block );
  }
 shared_block->load( in.n() , in.C , in.W , in.P , in.I , in.fxd );
 shared_block->set_objective_sense( in.max );
 solve_all( shared_block , shared_slv , label );
 }

/*--------------------------------------------------------------------------*/
/*------------------------------- CASES ------------------------------------*/
/*--------------------------------------------------------------------------*/

/// random instances of every kind: signs, continuous items, fixings, senses

void test_random( void )
{
 std::mt19937 rg( 17 );
 for( int k = 0 ; k < 120 ; ++k ) {
  const Index n = 1 + k % 12;
  const bool max = k % 2;
  // positive data first, then mixed signs, then with fixings and
  // continuous items
  Inst in;
  if( k < 40 )
   in = random_inst( rg , n , 1 , 20 , 1 , 30 , 0 , 0 , max );
  else if( k < 80 )
   in = random_inst( rg , n , -10 , 20 , -15 , 30 , 0 , 0 , max );
  else
   in = random_inst( rg , n , -10 , 20 , -15 , 30 , 0.3 , 0.3 , max );
  run( in , "random " + std::to_string( k ) );
  }
 }

/// a new instance loaded while the Block is lock()-ed in this thread
/** The NBModification reaches the Solver while the Block is owned by whoever
 * has loaded it: they must not read the Block there, which would fail the
 * read_lock() and throw, but at their next compute(). */

void test_load_locked( void )
{
 std::mt19937 rg( 23 );
 auto b = build( random_inst( rg , 8 , 1 , 20 , 1 , 30 , 0 , 0 , true ) );
 auto slv = attach( b );
 solve_all( b , slv , "before the locked load" );

 for( int k = 0 ; k < 3 ; ++k ) {
  const Inst in = random_inst( rg , 6 + k , -10 , 20 , -15 , 30 , 0 , 0.3 ,
                               k % 2 );
  const int owner = 0;
  check( b->lock( & owner ) , "the Block cannot be locked" );
  try {
   b->load( in.n() , in.C , in.W , in.P , in.I , in.fxd );
   b->set_objective_sense( in.max );
   }
  catch( std::exception & e ) {
   check( false , std::string( "load() of a locked Block throws " ) +
          e.what() );
   }
  b->unlock( & owner );
  solve_all( b , slv , "after the locked load " + std::to_string( k ) );
  }

 b->unregister_Solvers( true );
 delete b;
 }

/// the lock of the Block in compute() of the Solver of the module

void test_compute_locked( void )
{
 std::mt19937 rg( 29 );
 auto b = build( random_inst( rg , 8 , 1 , 20 , 1 , 30 , 0 , 0 , true ) );
 for( auto & sv : attach( b ) ) {
  Solver * s = sv.s;
  if( ! ( dynamic_cast< DPBinaryKnapsackSolver * >( s ) ||
          dynamic_cast< CoreDPBinaryKnapsackSolver * >( s ) ||
          dynamic_cast< GreedyRelaxationBinaryKnapsackSolver * >( s ) ) )
   continue;  // the external ones are not looked at here
  const int other = 0;

  // a lock of another thread: compute() waits until it is given back
  {
   std::latch held( 1 );
   std::latch release( 1 );
   std::atomic< bool > done = false;
   bool locked = false;
   int st = Solver::kUnEval;
   std::thread holder( [ & ]() {
    locked = b->lock( & other );
    held.count_down();
    release.wait();
    if( locked )
     b->unlock( & other );
    } );
   held.wait();
   std::thread solver( [ & ]() {
    st = s->compute();
    done = true;
    } );
   std::this_thread::sleep_for( std::chrono::milliseconds( 100 ) );
   const bool waited = ! done;
   release.count_down();
   holder.join();
   solver.join();
   check( locked && waited && ( st == Solver::kOK ) ,
          sv.name + " waits for the lock of another thread" );
   }

  // a lock of another owner in this thread
  check( b->lock( & other ) , "the Block locked by another owner" );
  check( s->compute() == Solver::kBlockLocked ,
         sv.name + " gives kBlockLocked under another owner" );
  b->unlock( & other );

  // a lock of the identity of the Solver, as lent to it
  check( b->lock( s->id() ) , "the Block locked by the identity" );
  check( ( s->compute() == Solver::kOK ) && b->is_owned_by( s->id() ) ,
         sv.name + " goes on under its identity" );
  b->unlock( s->id() );

  // the Block is free after compute()
  const bool free = b->lock( & other );
  check( free , sv.name + " gives the Block back" );
  if( free )
   b->unlock( & other );
  }

 b->unregister_Solvers( true );
 delete b;
 }

/// capacity 0: only what weighs nothing or less fits

void test_capacity_zero( void )
{
 Inst in;
 in.C = 0;
 in.W = { 3 , 5 , 2 , 7 };
 in.P = { 4 , 6 , 1 , 9 };
 in.I.assign( 4 , true );
 run( in , "capacity 0, positive weights" );

 in.W = { 3 , -2 , 0 , 7 };
 in.P = { 4 , 1 , 2 , 9 };
 run( in , "capacity 0, a negative and a zero weight" );

 in.max = false;
 in.P = { -4 , 6 , 1 , -9 };
 run( in , "capacity 0, min" );
 }

/// every item weighs more than the capacity, so the optimum is 0

void test_all_too_heavy( void )
{
 Inst in;
 in.C = 4;
 in.W = { 5 , 9 , 6 , 12 , 7 };
 in.P = { 10 , 3 , 8 , 20 , 1 };
 in.I.assign( 5 , true );
 run( in , "every item above the capacity" );

 in.I = { true , false , true , false , true };
 run( in , "every item above the capacity, some continuous" );
 }

/// the capacity takes every item, so the optimum takes all the profitable ones

void test_all_fit( void )
{
 Inst in;
 in.C = 100;
 in.W = { 5 , 9 , 6 , 12 , 7 };
 in.P = { 10 , 3 , 8 , 20 , 1 };
 in.I.assign( 5 , true );
 run( in , "every item fitting" );

 in.C = 39;   // exactly the total weight
 in.P = { 10 , -3 , 8 , 20 , -1 };
 run( in , "every item fitting exactly, some unprofitable" );
 }

/// items of weight 0, taken if and only if profitable

void test_zero_weights( void )
{
 Inst in;
 in.C = 6;
 in.W = { 0 , 4 , 0 , 3 , 0 , 5 };
 in.P = { 3 , 5 , -2 , 4 , 0 , 6 };
 in.I.assign( 6 , true );
 run( in , "zero weights" );

 in.max = false;
 run( in , "zero weights, min" );

 in.I = { false , true , false , true , false , false };
 run( in , "zero weights, some continuous" );
 }

/// negative weights, profits and capacity, empty or not

void test_negative( void )
{
 Inst in;
 in.C = -3;
 in.W = { -4 , 2 , -1 , 5 , -2 };
 in.P = { -6 , 3 , 2 , 7 , -1 };
 in.I.assign( 5 , true );
 run( in , "negative capacity, feasible" );

 in.C = -8;
 run( in , "negative capacity, empty" );

 in.C = 5;
 in.W = { -3 , -5 , 4 , -1 };
 in.P = { -2 , -7 , -1 , -4 };
 in.I.assign( 4 , true );
 run( in , "every profit negative" );

 in.max = false;
 run( in , "every profit negative, min" );
 }

/// no item at all

void test_no_items( void )
{
 Inst in;
 in.C = 5;
 run( in , "no items" );

 in.C = -1;
 run( in , "no items, negative capacity" );
 }

/// items fixed to 0 and to 1, in the load() and by fix_x(), then unfixed

void test_fixed( void )
{
 Inst in;
 in.C = 10;
 in.W = { 6 , 5 , 4 , 3 , -2 , 7 };
 in.P = { 9 , 7 , 5 , 3 , 4 , -1 };
 in.I.assign( 6 , true );
 in.fxd = { 1 , 0 , 2 , 0 , 1 , 2 };
 run( in , "fixed in the load()" );

 in.fxd = { 2 , 2 , 0 , 0 , 0 , 0 };
 run( in , "fixed to 1 beyond the capacity" );

 // the conditional bounds of the Block take the fixed items at their value:
 // a profitable item of negative weight fixed to 0 is not in the lower bound,
 // an unprofitable one fixed to 1 is in the upper bound
 Inst sm;
 sm.C = 3;
 sm.W = { -1 , 2 , 1 };
 sm.P = { 5 , 1 , -2 };
 sm.I.assign( 3 , true );
 sm.fxd = { 1 , 0 , 2 };
 run( sm , "bounds with fixed items" );

 // the same fixings made on a Block with every Solver attached
 in.fxd.clear();
 auto b = build( in );
 auto slv = attach( b );
 solve_all( b , slv , "before the fixings" );
 b->fix_x( false , 0 );
 b->fix_x( true , 5 );
 solve_all( b , slv , "fix_x( i )" );
 std::vector< bool > val = { true , false };
 b->fix_x( val.begin() , Block::Range( 2 , 4 ) );
 solve_all( b , slv , "fix_x( Range )" );
 b->unfix_x( 0 );
 solve_all( b , slv , "unfix_x( i )" );
 // an unordered Subset: nms[ h ] takes value[ h ], whatever the order
 b->fix_x( val.begin() , Block::Subset{ 4 , 1 } );
 check( ( read( *b ).fxd[ 4 ] == 2 ) && ( read( *b ).fxd[ 1 ] == 1 ) ,
        "fix_x( unordered Subset ): item 4 fixed to " +
        std::to_string( read( *b ).fxd[ 4 ] - 1 ) + " and item 1 to " +
        std::to_string( read( *b ).fxd[ 1 ] - 1 ) + ", not to 1 and 0" );
 solve_all( b , slv , "fix_x( Subset )" );
 b->unfix_x( Block::Subset{ 2 , 5 } );
 solve_all( b , slv , "unfix_x( Subset )" );
 b->unfix_x();
 solve_all( b , slv , "unfix_x()" );
 check( read( *b ).fxd == std::vector< unsigned char >( 6 , 0 ) ,
        "unfix_x() leaves something fixed" );
 b->unregister_Solvers( true );
 delete b;
 }

/// both senses, and the change from one to the other

void test_sense( void )
{
 Inst in;
 in.C = 9;
 in.W = { 4 , -3 , 5 , 2 , 6 };
 in.P = { 3 , -2 , -6 , 5 , 4 };
 in.I = { true , true , true , false , true };
 auto b = build( in );
 auto slv = attach( b );
 solve_all( b , slv , "max" );
 b->set_objective_sense( false );
 solve_all( b , slv , "max changed to min" );
 b->set_objective_sense( true );
 solve_all( b , slv , "min changed back to max" );
 b->unregister_Solvers( true );
 delete b;
 }

/// a sequence of changes on one Block, every Solver re-solving after each

void test_reoptimization( void )
{
 std::mt19937 rg( 23 );
 std::uniform_real_distribution< double > u01( 0 , 1 );
 std::uniform_int_distribution< int > uw( -4 , 15 ) , up( -6 , 20 );
 for( int r = 0 ; r < 4 ; ++r ) {
  const Index n = 6 + 2 * r;
  Inst in = random_inst( rg , n , 1 , 15 , 1 , 20 , 0 , 0 , r % 2 );
  auto b = build( in );
  auto slv = attach( b );
  solve_all( b , slv , "run " + std::to_string( r ) + " start" );
  std::uniform_int_distribution< Index > ui( 0 , n - 1 );

  for( int step = 0 ; step < 40 ; ++step ) {
   const std::string at = "run " + std::to_string( r ) + " step " +
                          std::to_string( step );
   const Index i = ui( rg ) , j = ui( rg );
   const Index lo = std::min( i , j ) , hi = std::max( i , j ) + 1;
   dVec vals;
   for( Index k = lo ; k < hi ; ++k )
    vals.push_back( up( rg ) );
   std::string what;
   switch( step % 10 ) {
    case( 0 ): b->chg_profit( up( rg ) , i ); what = "chg_profit"; break;
    case( 1 ): b->chg_weight( uw( rg ) , i ); what = "chg_weight"; break;
    case( 2 ):
     b->chg_capacity( std::round( u01( rg ) * 40 ) - 5 );
     what = "chg_capacity";
     break;
    case( 3 ):
     b->chg_profits( Block::MF_dbl_sp( vals ) , Block::Range( lo , hi ) );
     what = "chg_profits( Range )";
     break;
    case( 4 ): {
     for( auto & v : vals ) v = uw( rg );
     b->chg_weights( Block::MF_dbl_sp( vals ) , Block::Range( lo , hi ) );
     what = "chg_weights( Range )";
     break;
     }
    case( 5 ):
     if( b->is_fixed( i ) ) { b->unfix_x( i ); what = "unfix_x"; }
     else { b->fix_x( u01( rg ) < 0.5 , i ); what = "fix_x"; }
     break;
    case( 6 ): {
     // an unordered Subset: nms[ h ] takes the h-th value
     if( i == j ) {
      b->chg_profit( up( rg ) , i );
      what = "chg_profit";
      break;
      }
     dVec v2 = { double( up( rg ) ) , double( up( rg ) ) };
     const Index hi2 = std::max( i , j ) , lo2 = std::min( i , j );
     b->chg_profits( Block::MF_dbl_sp( v2 ) , Block::Subset{ hi2 , lo2 } );
     check( ( b->get_Profit( hi2 ) == v2[ 0 ] ) &&
            ( b->get_Profit( lo2 ) == v2[ 1 ] ) , at + ": chg_profits( "
            "unordered Subset ) pairs the values with other items" );
     what = "chg_profits( Subset )";
     break;
     }
    case( 7 ): {
     dVec v2 = { double( uw( rg ) ) };
     b->chg_weights( Block::MF_dbl_sp( v2 ) , Block::Subset{ i } );
     what = "chg_weights( Subset )";
     break;
     }
    case( 8 ):
     b->set_objective_sense( b->get_objective_sense() != Objective::eMax );
     what = "set_objective_sense";
     break;
    case( 9 ):
     b->chg_integrality( ! b->get_Integrality( i ) , i );
     what = "chg_integrality";
     break;
    }
   solve_all( b , slv , at + " " + what );
   }
  b->unregister_Solvers( true );
  delete b;
  }
 }

/// the same changes made through the abstract representation

/// what each BinaryKnapsackBlockMod says it changes [see
/// Modification::changes()], against what the change does to the model,
/// written down here: a weight is a coefficient of the knapsack Constraint
/// and the capacity its side, the profits and the sense the Objective, each
/// in the direction of the change when all the values move the same way;
/// fixing an item shrinks the feasible region and unfixing it enlarges it,
/// and the integrality is that of the Variable

void test_changes( void )
{
 using M = Modification;
 using BM = BinaryKnapsackBlockMod;
 Inst in;
 in.C = 8;
 in.W = { 5 , 4 , 6 };
 in.P = { 8 , 6 , 9 };
 in.I.assign( 3 , true );
 auto b = build( in );
 auto fs = new FakeSolver();
 b->register_Solver( fs );

 // the call has to issue exactly one BinaryKnapsackBlockMod, of type t,
 // saying that it changes c
 const auto one = [ & ]( const std::function< void( void ) > & call , int t ,
			 M::ModConcern c , const std::string & what ) {
  {
   auto lck = fs->scoped_lock_Modification_list();
   fs->get_Modification_list().clear();
   }
  call();
  std::vector< std::shared_ptr< BM > > got;
  auto lck = fs->scoped_lock_Modification_list();
  for( auto & mod : fs->get_Modification_list() )
   if( auto bm = std::dynamic_pointer_cast< BM >( mod ) )
    got.push_back( bm );
  fs->get_Modification_list().clear();
  lck.unlock();
  if( ! check( got.size() == 1 , what + ": " + std::to_string( got.size() )
	       + " BinaryKnapsackBlockMod instead of 1" ) )
   return;
  check( got.front()->type() == t , what + ": type " +
	 std::to_string( got.front()->type() ) + " instead of " +
	 std::to_string( t ) );
  check( got.front()->changes() == c , what + ": it says it changes " +
	 std::to_string( got.front()->changes() ) + " instead of " +
	 std::to_string( c ) );
  };

 // a weight up, a capacity down: the region only shrinks; a weight
 // down, a capacity up: it only grows; weights both ways: either
 const auto W = M::eModPhys | M::eModCnsCoef;
 const auto C = M::eModPhys | M::eModCnsSide;
 const auto P = M::eModPhys | M::eModObj;
 one( [ & ]() { b->chg_weight( 7 , 1 ); } , BM::eChgWeight ,
      W | M::eRegnShrink , "a weight up" );
 one( [ & ]() { b->chg_weight( 4 , 1 ); } , BM::eChgWeight ,
      W | M::eRegnGrow , "a weight down" );
 one( [ & ]() {
       dVec w = { 6 , 5 };
       b->chg_weights( w , Block::Range( 0 , 2 ) ); } , BM::eChgWeight ,
      W | M::eRegnShrink , "weights up" );
 one( [ & ]() {
       dVec w = { 4 , 7 };
       b->chg_weights( w , Block::Subset( { 1 , 2 } ) , true ); } ,
      BM::eChgWeight , W | M::eRegnShrink | M::eRegnGrow ,
      "weights both ways" );
 one( [ & ]() { b->chg_capacity( 10 ); } , BM::eChgCapacity ,
      C | M::eRegnGrow , "the capacity up" );
 one( [ & ]() { b->chg_capacity( 8 ); } , BM::eChgCapacity ,
      C | M::eRegnShrink , "the capacity down" );
 // a profit up (down) makes the objective only increase (decrease),
 // whatever the sense
 one( [ & ]() { b->chg_profit( 3 , 0 ); } , BM::eChgProfit ,
      P | M::eObjDown , "a profit down" );
 one( [ & ]() { b->chg_profit( 8 , 0 ); } , BM::eChgProfit ,
      P | M::eObjUp , "a profit up" );
 one( [ & ]() {
       dVec p = { 9 , 5 };
       b->chg_profits( p , Block::Subset( { 0 , 1 } ) , false ); } ,
      BM::eChgProfit , P | M::eObjUp | M::eObjDown , "profits both ways" );
 one( [ & ]() { b->set_objective_sense( false ); } , BM::eChgSense ,
      M::eModPhys | M::eModObj | M::eObjUp | M::eObjDown , "the sense" );
 one( [ & ]() { b->fix_x( true , 2 ); } , BM::eFixX ,
      M::eModPhys | M::eModVarData | M::eRegnShrink , "a fixing" );
 one( [ & ]() { b->unfix_x( 2 ); } , BM::eUnfixX ,
      M::eModPhys | M::eModVarData | M::eRegnGrow , "an unfixing" );
 one( [ & ]() { b->chg_integrality( false , 1 ); } , BM::eChgIntegrality ,
      M::eModPhys | M::eModVarType | M::eRegnShrink | M::eRegnGrow ,
      "an integrality" );

 b->unregister_Solver( fs );
 delete fs;
 delete b;
 }

/*--------------------------------------------------------------------------*/
/// a FakeSolver that reads only some kinds of Modification

class ReadsSolver : public FakeSolver
{
 public:

 explicit ReadsSolver( Modification::ModConcern reads ) : f_reads( reads ) {}

 [[nodiscard]] Modification::ModConcern concerned_by( void ) const override {
  return( f_reads );
  }

 Modification::ModConcern f_reads;
 };

/*--------------------------------------------------------------------------*/
/// each reader gets the Modification of its own representation only
/** The Solver of the module read the physical representation alone [see
 * Solver::concerned_by()]. With the abstract representation there, a reader
 * of the physical representation and one of the abstract one get each change
 * in their own representation, whichever side it is made on, and without the
 * reader of one representation its Modification are not even issued. */

void test_concern( void )
{
 using M = Modification;
 using BM = BinaryKnapsackBlockMod;
 Inst in;
 in.C = 12;
 in.W = { 5 , 4 , 6 , 3 };
 in.P = { 8 , 6 , 9 , 4 };
 in.I.assign( 4 , true );
 auto b = build( in );
 b->generate_abstract_constraints();
 b->generate_objective();

 for( auto & s : attach( b ) )
  check( s.s->concerned_by() == M::eModPhys , s.name + " reads more than "
	 "the physical representation" );
 b->unregister_Solvers( true );

 auto lfo = static_cast< LinearFunction * >(
			b->get_objective< FRealObjective >()->get_function() );

 // the physical and the abstract Modification a reader got since the last
 // call, an NBModification (which reaches anyone) counted in neither
 const auto got = []( ReadsSolver * r ) {
  std::array< std::size_t , 2 > n{ 0 , 0 };
  auto lck = r->scoped_lock_Modification_list();
  for( auto & mod : r->get_Modification_list() )
   if( std::dynamic_pointer_cast< BM >( mod ) )
    ++n[ 0 ];
   else
    if( ! std::dynamic_pointer_cast< NBModification >( mod ) )
     ++n[ 1 ];
  r->get_Modification_list().clear();
  return( n );
  };
 using A = std::array< std::size_t , 2 >;

 auto phys = new ReadsSolver( M::eModPhys );
 auto abst = new ReadsSolver( M::eModAbst );
 b->register_Solver( phys );
 b->register_Solver( abst );
 got( phys );
 got( abst );

 b->chg_profit( 7 , 0 );
 check( got( phys ) == ( A{ 1 , 0 } ) , "chg_profit(): the physical reader "
	"does not get just the BinaryKnapsackBlockMod" );
 auto n = got( abst );
 check( ( n[ 0 ] == 0 ) && ( n[ 1 ] > 0 ) , "chg_profit(): the abstract "
	"reader does not get just abstract Modification" );
 lfo->modify_coefficient( 1 , 5 );
 check( got( phys ) == ( A{ 1 , 0 } ) , "a coefficient of the objective: "
	"the physical reader does not get just the BinaryKnapsackBlockMod" );
 check( got( abst ) == ( A{ 0 , 1 } ) , "a coefficient of the objective: "
	"the abstract reader does not get just its Modification" );
 b->fix_x( true , 2 );
 check( got( phys ) == ( A{ 1 , 0 } ) , "fix_x(): the physical reader does "
	"not get just the BinaryKnapsackBlockMod" );
 n = got( abst );
 check( ( n[ 0 ] == 0 ) && ( n[ 1 ] > 0 ) , "fix_x(): the abstract reader "
	"does not get just abstract Modification" );

 // the reader of the physical representation alone
 b->unregister_Solver( abst );
 check( ! b->issue_mod( eNoBlck , M::eModObj ) , "an abstract Modification "
	"would be issued with nobody reading it" );
 b->chg_weight( 2 , 3 );
 check( got( phys ) == ( A{ 1 , 0 } ) , "chg_weight() with the physical "
	"reader alone" );
 auto lfc = static_cast< LinearFunction * >(
	 b->get_static_constraint< FRowConstraint >( 0 )->get_function() );
 check( lfc->get_coefficient( 3 ) == 2 , "the weight does not reach the "
	"abstract representation" );

 // the reader of the abstract representation alone
 b->unregister_Solver( phys , true );
 b->register_Solver( abst );
 got( abst );
 check( ! b->issue_pmod( eNoBlck , BM::changes_of( BM::eChgProfit ) ) ,
	"a physical Modification would be issued with nobody reading it" );
 b->chg_profit( 3 , 0 );
 n = got( abst );
 check( ( n[ 0 ] == 0 ) && ( n[ 1 ] > 0 ) , "chg_profit() with the abstract "
	"reader alone" );
 lfo->modify_coefficient( 1 , 2 );
 check( got( abst ) == ( A{ 0 , 1 } ) , "a coefficient of the objective with "
	"the abstract reader alone" );
 check( b->get_Profit( 1 ) == 2 , "the coefficient does not reach the "
	"profit" );

 b->unregister_Solver( abst , true );
 delete b;
 }

/*--------------------------------------------------------------------------*/

void test_abstract_modifications( void )
{
 Inst in;
 in.C = 12;
 in.W = { 5 , 4 , 6 , 3 , 2 , 7 };
 in.P = { 8 , 6 , 9 , 4 , 3 , 10 };
 in.I.assign( 6 , true );
 auto b = build( in );
 b->generate_abstract_constraints();
 b->generate_objective();
 auto slv = attach( b );
 solve_all( b , slv , "abstract, start" );

 auto obj = b->get_objective< FRealObjective >();
 auto lfo = static_cast< LinearFunction * >( obj->get_function() );
 auto cns = b->get_static_constraint< FRowConstraint >( 0 );
 assert( cns );
 auto lfc = static_cast< LinearFunction * >( cns->get_function() );

 // a C05FunctionModLinRngd on the objective, as FrankWolfeSolver issues
 lfo->modify_coefficient( 2 , -3 );
 check( b->get_Profit( 2 ) == -3 , "the profit does not follow its "
        "coefficient in the objective" );
 solve_all( b , slv , "abstract, a coefficient of the objective" );

 // a C05FunctionModLinSbst on the objective
 lfo->modify_coefficients( dVec{ 1 , 12 } , Block::Subset{ 0 , 4 } );
 solve_all( b , slv , "abstract, a Subset of the objective" );

 // a coefficient and a Range of the constraint
 lfc->modify_coefficient( 1 , 9 );
 check( b->get_Weight( 1 ) == 9 , "the weight does not follow its "
        "coefficient in the constraint" );
 solve_all( b , slv , "abstract, a coefficient of the constraint" );
 lfc->modify_coefficients( dVec{ 1 , -2 } , Block::Range( 3 , 5 ) );
 solve_all( b , slv , "abstract, a Range of the constraint" );

 // the right-hand side of the constraint
 cns->set_rhs( 7 );
 check( b->get_Capacity() == 7 , "the capacity does not follow the RHS" );
 solve_all( b , slv , "abstract, the RHS" );

 // a ColVariable fixed to 1 and one to 0, and one unfixed again
 b->get_Var( 5 )->set_value( 1 );
 b->get_Var( 5 )->is_fixed( true );
 b->get_Var( 0 )->set_value( 0 );
 b->get_Var( 0 )->is_fixed( true );
 check( b->is_fixed( 5 ) && b->is_fixed( 0 ) , "the Block does not see "
        "the fixed ColVariable" );
 solve_all( b , slv , "abstract, ColVariable fixed" );
 b->get_Var( 0 )->is_fixed( false );
 solve_all( b , slv , "abstract, ColVariable unfixed" );

 // the sense of the Objective
 obj->set_sense( Objective::eMin );
 check( b->get_objective_sense() == Objective::eMin , "the Block does not "
        "follow the sense of the Objective" );
 solve_all( b , slv , "abstract, the sense" );

 // a Variable taken out of the objective has no item its coefficient is
 // translated into, and is refused rather than leaving the profit there
 bool refused = false;
 try {
  lfo->remove_variable( 3 );
  }
 catch( const std::invalid_argument & ) {
  refused = true;
  }
 check( refused , "a Variable taken out of the objective is not refused" );

 b->unregister_Solvers( true );
 delete b;
 }

/// the abstract representation says the same as the physical one

void test_abstract_representation( void )
{
 Inst in;
 in.C = 11;
 in.W = { 5 , 4 , -6 , 3 , 2 };
 in.P = { 8 , 6 , -9 , 4 , 3 };
 in.I = { true , true , true , false , true };
 in.max = false;
 for( auto & p : in.P ) p = - p;
 auto b = build( in );
 b->generate_abstract_constraints();
 b->generate_objective();

 auto & x = * b->get_static_variable_v< ColVariable >( 0 );
 check( x.size() == in.n() , "not one ColVariable per item" );
 for( Index i = 0 ; i < in.n() ; ++i )
  check( x[ i ].is_integer() == bool( in.I[ i ] ) , "ColVariable " +
         std::to_string( i ) + " of the wrong integrality" );

 auto cns = b->get_static_constraint< FRowConstraint >( 0 );
 auto lfc = static_cast< LinearFunction * >( cns->get_function() );
 auto obj = b->get_objective< FRealObjective >();
 auto lfo = static_cast< LinearFunction * >( obj->get_function() );
 check( cns->get_rhs() == in.C , "the RHS is not the capacity" );
 check( obj->get_sense() == Objective::eMin , "the Objective is not min" );
 for( Index i = 0 ; i < in.n() ; ++i )
  check( ( lfc->get_coefficient( i ) == in.W[ i ] ) &&
         ( lfo->get_coefficient( i ) == in.P[ i ] ) , "coefficient " +
         std::to_string( i ) + " is not the data" );

 // the solution written in the ColVariable, feasible either way and worth
 // the optimum in the Objective
 auto s = Solver::new_Solver( "DPBinaryKnapsackSolver" );
 b->register_Solver( s );
 check( s->compute() == Solver::kOK , "abstract: the DP does not solve" );
 s->get_var_solution();
 check( b->is_feasible( true ) && b->is_feasible( false ) ,
        "abstract: the solution is not feasible" );
 const double opt = optimum( in );
 check( close( b->get_objective_value() , opt ) , "abstract: the Objective "
        "is worth " + str( b->get_objective_value() ) + ", not " +
        str( opt ) );

 // the Solution of the Block reads the ColVariable back
 auto sol = b->get_Solution( nullptr , false );
 auto ks = dynamic_cast< BinaryKnapsackSolution * >( sol );
 if( check( ks != nullptr , "abstract: no BinaryKnapsackSolution" ) )
  check( close( evaluate( in , ks->get_x() ).first , opt ) ,
         "abstract: the Solution of the Block is not the optimum" );
 delete sol;

 // an infeasible point is seen as such
 for( Index i = 0 ; i < in.n() ; ++i )
  b->set_x( i , in.W[ i ] > 0 ? 1 : 0 );
 check( ! b->is_feasible( true ) , "abstract: an infeasible point passes" );

 b->unregister_Solvers( true );
 delete b;
 }

/// the feasibility check: relaxed constraint and tolerances

void test_feasibility( void )
{
 Inst in;
 in.C = 10;
 in.W = { 6 , 5 };
 in.P = { 1 , 1 };
 in.I = { false , false };
 auto b = build( in );
 b->generate_abstract_variables();
 b->generate_abstract_constraints();

 // weight exactly 10: feasible with the default exact check
 b->set_x( 0 , 1 );
 b->set_x( 1 , 0.8 );
 check( b->is_feasible( true ) && b->is_feasible( false ) ,
        "feasibility: a point on the capacity fails" );

 // weight 11: a violation of 1, i.e., 0.1 relative to the capacity
 b->set_x( 1 , 1 );
 check( ( ! b->is_feasible( true ) ) && ( ! b->is_feasible( false ) ) ,
        "feasibility: an infeasible point passes" );

 auto cns = b->get_static_constraint< FRowConstraint >( 0 );
 if( check( cns != nullptr , "feasibility: no knapsack constraint" ) ) {
  cns->relax( true );
  check( b->is_feasible( true ) , "feasibility: the violated constraint is "
         "relaxed, yet the abstract check fails" );
  check( ! b->is_feasible( false ) , "feasibility: the physical check reads "
         "the relaxed constraint" );
  cns->relax( false );
  check( ! b->is_feasible( true ) , "feasibility: the constraint is no "
         "longer relaxed, yet the point passes" );
  }

 SimpleConfiguration< double > rel005( 0.05 ) , rel02( 0.2 );
 check( ( ! b->is_feasible( true , & rel005 ) ) &&
        ( ! b->is_feasible( false , & rel005 ) ) ,
        "feasibility: a relative violation of 0.1 within 0.05" );
 check( b->is_feasible( true , & rel02 ) && b->is_feasible( false , & rel02 ) ,
        "feasibility: a relative violation of 0.1 beyond 0.2" );

 SimpleConfiguration< std::pair< double , int > > abs05( { 0.5 , 0 } ) ,
                                                  abs2( { 2 , 0 } );
 check( ( ! b->is_feasible( true , & abs05 ) ) &&
        ( ! b->is_feasible( false , & abs05 ) ) ,
        "feasibility: a violation of 1 within an absolute 0.5" );
 check( b->is_feasible( true , & abs2 ) && b->is_feasible( false , & abs2 ) ,
        "feasibility: a violation of 1 beyond an absolute 2" );

 // the bounds of the Variable are checked with the tolerance too
 b->set_x( 0 , 0 );
 b->set_x( 1 , 1.1 );
 check( ! b->is_feasible( false , & rel005 ) ,
        "feasibility: x = 1.1 passes within 0.05" );
 check( b->is_feasible( false , & rel02 ) ,
        "feasibility: x = 1.1 fails within 0.2" );

 delete b;
 }

/// serialize and deserialize a Block through a netCDF file

void test_netcdf( void )
{
 const auto file = std::filesystem::temp_directory_path() /
  ( "BinaryKnapsackBlock_test_" + std::to_string( std::random_device()() ) +
    ".nc4" );

 auto round_trip = [ & ]( const Inst & in , const std::string & label ) {
  auto b = build( in );
  {
   netCDF::NcFile f( file.string() , netCDF::NcFile::replace );
   f.putAtt( "SMS++_file_type" , netCDF::NcInt() , eBlockFile );
   b->Block::serialize( f , eBlockFile );
   }
  delete b;

  auto nb = dynamic_cast< BinaryKnapsackBlock * >(
                                     Block::deserialize( file.string() ) );
  std::filesystem::remove( file );
  if( ! check( nb != nullptr , label + ": no BinaryKnapsackBlock back" ) )
   return;
  const Inst out = read( *nb );
  check( ( out.C == in.C ) && ( out.W == in.W ) && ( out.P == in.P ) &&
         ( out.I == in.I ) && ( out.max == in.max ) , label +
         ": the data are not the same" );
  auto slv = attach( nb );
  solve_all( nb , slv , label );
  nb->unregister_Solvers( true );
  delete nb;
  };

 Inst in;
 in.C = 13;
 in.W = { 5 , 4 , -6 , 3 , 2 , 0 };
 in.P = { 8.5 , 6 , -9 , 4 , 3 , 1 };
 in.I.assign( 6 , true );
 round_trip( in , "netCDF, max" );

 in.max = false;
 in.P = { -8.5 , 6 , -9 , -4 , 3 , -1 };
 in.I = { true , false , true , true , false , true };
 round_trip( in , "netCDF, min with continuous items" );

 in.C = 0;
 round_trip( in , "netCDF, capacity 0" );
 }

/// the Change of the Block through a netCDF file, and their apply() with
/// the ModParam it is given

void test_change_netcdf( void )
{
 using BC = BinaryKnapsackBlockChange;
 const auto file = std::filesystem::temp_directory_path() /
  ( "BinaryKnapsackBlock_change_" + std::to_string( std::random_device()() )
    + ".nc4" );

 const auto round_trip = [ & ]( const BC & chg , const std::string & what ) {
  static_cast< const Change & >( chg ).serialize( file.string() );
  std::unique_ptr< Change > back( Change::deserialize( file.string() ) );
  std::filesystem::remove( file );
  auto bc = dynamic_cast< BC * >( back.get() );
  if( ! check( bc != nullptr , what + ": no Change back" ) )
   return;
  bool same = ( bc->type() == chg.type() ) && ( bc->data() == chg.data() ) &&
              ( bc->num_items() == chg.num_items() );
  for( Index k = 0 ; same && ( k < chg.num_items() ) ; ++k )
   same = ( bc->item( k ) == chg.item( k ) );
  check( same , what + ": the Change read back is not the one written" );
  };

 round_trip( BinaryKnapsackBlockSbstChange( BC::eChgWeight , { 7 , 2 } ,
					     { 3 , 1 } ) ,
	     "SbstChange of the weights" );
 round_trip( BinaryKnapsackBlockSbstChange( BC::eFixX , { 1 } , { 4 } ) ,
	     "SbstChange of a fixing" );
 round_trip( BinaryKnapsackBlockSbstChange( BC::eUnfixX , {} , {} ) ,
	     "empty SbstChange of an unfixing" );
 round_trip( BinaryKnapsackBlockRngdChange( BC::eChgProfit , { 5 , 6 } ,
					     Block::Range( 1 , 3 ) ) ,
	     "RngdChange of the profits" );

 // with eNoMod the change is done and no Modification is issued, with
 // eNoBlck it is issued
 Inst in;
 in.C = 10;
 in.W = { 5 , 4 , 6 , 3 , 2 };
 in.P = { 8 , 6 , 9 , 4 , 1 };
 in.I.assign( 5 , true );
 auto b = build( in );
 auto r = new ReadsSolver( Modification::eModPhys );
 b->register_Solver( r );
 const auto issued = [ & ]( void ) {
  auto lck = r->scoped_lock_Modification_list();
  const auto n = r->get_Modification_list().size();
  r->get_Modification_list().clear();
  return( n );
  };
 issued();

 for( const auto mp : { eNoMod , eNoBlck } ) {
  const std::string how = mp == eNoMod ? "eNoMod" : "eNoBlck";
  const auto apply = [ & ]( BC && chg , const std::string & what ) {
   std::unique_ptr< Change > undo( chg.apply( b , false , mp , mp ) );
   const auto n = issued();
   check( ( mp == eNoMod ) == ( n == 0 ) , what + " with " + how + ": " +
	  std::to_string( n ) + " Modification issued" );
   };
  apply( BinaryKnapsackBlockSbstChange( BC::eFixX , { 1 , 0 } , { 3 , 1 } ) ,
	 "SbstChange of a fixing" );
  check( b->is_fixed( 3 ) && b->is_fixed( 1 ) , "SbstChange of a fixing "
	 "with " + how + ": the items are not fixed" );
  apply( BinaryKnapsackBlockSbstChange( BC::eUnfixX , {} , { 3 , 1 } ) ,
	 "SbstChange of an unfixing" );
  apply( BinaryKnapsackBlockRngdChange( BC::eFixX , { 1 , 1 } ,
					Block::Range( 0 , 2 ) ) ,
	 "RngdChange of a fixing" );
  apply( BinaryKnapsackBlockRngdChange( BC::eUnfixX , {} ,
					Block::Range( 0 , 2 ) ) ,
	 "RngdChange of an unfixing" );
  check( ! ( b->is_fixed( 0 ) || b->is_fixed( 1 ) || b->is_fixed( 3 ) ) ,
	 "the unfixings with " + how + " leave something fixed" );
  }

 b->unregister_Solvers( true );
 delete b;
 }

/// the R3 copy is the same problem, and the solutions go back and forth

void test_R3_copy( void )
{
 Inst in;
 in.C = 10;
 in.W = { 5 , 4 , 6 , 3 , -2 };
 in.P = { 8 , 6 , 9 , 4 , -3 };
 in.I = { true , true , false , true , true };
 in.fxd = { 0 , 0 , 0 , 2 , 0 };
 auto b = build( in );
 auto c = dynamic_cast< BinaryKnapsackBlock * >( b->get_R3_Block() );
 if( ! check( c != nullptr , "R3: no BinaryKnapsackBlock copy" ) ) {
  delete b;
  return;
  }
 const Inst out = read( *c );
 check( ( out.C == in.C ) && ( out.W == in.W ) && ( out.P == in.P ) &&
        ( out.I == in.I ) && ( out.fxd == in.fxd ) && ( out.max == in.max ) ,
        "R3: the copy has other data" );

 auto s = Solver::new_Solver( "DPBinaryKnapsackSolver" );
 c->register_Solver( s );
 check( s->compute() == Solver::kOK , "R3: the DP does not solve the copy" );
 check( close( s->get_var_value() , optimum( in ) ) , "R3: the copy has "
        "another optimum" );
 s->get_var_solution();
 b->map_back_solution( c );
 dVec x( in.n() );
 b->get_x( x.begin() );
 check( close( evaluate( in , x ).first , optimum( in ) ) ,
        "R3: map_back_solution() does not bring the optimum back" );

 // and forward again, onto a copy whose free ColVariable are cleared (a
 // fixed one keeps its value [see ColVariable::set_value()])
 for( Index i = 0 ; i < in.n() ; ++i )
  if( ! c->is_fixed( i ) )
   c->set_x( i , 0 );
 b->map_forward_solution( c );
 dVec y( in.n() );
 c->get_x( y.begin() );
 check( x == y , "R3: map_forward_solution() does not bring it forward" );

 c->unregister_Solvers( true );
 delete c;
 delete b;
 }

/// the DP Solver want integer weights, the relaxation ones do not, and the
/// refusal leaves the Solver unlocked

void test_fractional_weights( void )
{
 Inst in;
 in.C = 7.5;
 in.W = { 2.5 , 3 , 4.25 , 1 };
 in.P = { 5 , 4 , 7 , 1 };
 in.I.assign( 4 , true );
 auto b = build( in );
 for( std::string cls : { "DPBinaryKnapsackSolver" ,
                          "CoreDPBinaryKnapsackSolver" } ) {
  auto s = Solver::new_Solver( cls );
  bool thrown = false;
  try {
   b->register_Solver( s );
   s->compute();
   }
  catch( std::invalid_argument & ) { thrown = true; }
  check( thrown , cls + " takes weights that are not integer" );
  // and the refusal gives the mutex of the Solver back
  bool free = false;
  std::thread t( [ & ]() {
   free = s->try_lock();
   if( free )
    s->unlock();
   } );
  t.join();
  check( free , cls + " is not left locked by the refusal" );
  b->unregister_Solver( s , true );
  }
 delete b;

 run( in , "fractional weights" , false );
 }

/// bounds rounded on values that are integers in exact arithmetic
/** The core enumeration rounds its upper bounds to integers: with weights
 * that are multiples of 84 (or of 42) the values computed in floating point
 * once landed just off the integer, the rounding lost a unit and the
 * optimum 5202 came out as 5201; the same weights divided by 84 never did. */

void test_rounding( void )
{
 const std::vector< std::pair< int , int > > wp = {
  { 84 , 110 } , { 84 , 110 } , { 84 , 110 } , { 84 , 110 } , { 84 , 109 } ,
  { 84 , 109 } , { 84 , 109 } , { 336 , 434 } , { 420 , 542 } ,
  { 420 , 542 } , { 252 , 325 } , { 336 , 433 } , { 252 , 324 } ,
  { 168 , 216 } , { 252 , 324 } , { 252 , 324 } , { 84 , 108 } ,
  { 84 , 108 } , { 252 , 324 } , { 420 , 539 } };
 for( int s : { 1 , 2 , 84 } ) {
  Inst in;
  for( const auto & [ w , p ] : wp ) {
   in.W.push_back( w / s );
   in.P.push_back( p );
   in.I.push_back( true );
   in.fxd.push_back( 0 );
   }
  in.C = 4032 / s;
  run( in , "rounding, weights / " + std::to_string( s ) );
  }
 }

/// the core DP with intReopt 3, 4 and 5 on the Block, as BSPar-reopt.txt

std::vector< CoreDPBinaryKnapsackSolver * > reopt_levels( Block * b )
{
 bsc( "BSPar-reopt.txt" )->apply( b );
 std::vector< CoreDPBinaryKnapsackSolver * > v;
 for( auto s : b->get_registered_solvers() )
  v.push_back( dynamic_cast< CoreDPBinaryKnapsackSolver * >( s ) );
 return( v );
 }

/// solves with each level, and checks the optimum and what each one reused
/** The outcome expected from intReopt 3, 4 and 5 is \p outcome[ 0 , 1 , 2 ]
 * [see CoreDPBinaryKnapsackSolver::get_reopt_outcome()]. */

void solve_levels( const std::vector< CoreDPBinaryKnapsackSolver * > & v ,
		   double z , const std::vector< int > & outcome ,
		   const std::string & what )
{
 for( auto s : v ) {
  const int level = s->get_int_par( s->int_par_str2idx( "intReopt" ) );
  const std::string at = "reopt: intReopt " + std::to_string( level ) +
                         ", " + what;
  check( s->compute() == Solver::kOK , at + " fails" );
  check( std::abs( s->get_var_value() - z ) < 1e-9 ,
	 at + " gives a wrong optimum" );
  check( s->get_reopt_outcome() == outcome[ level - 3 ] ,
	 at + " reuses the wrong amount" );
  }
 }

/// what each kind of change lets the core DP reuse of the previous solve

/// the restart of DPBinaryKnapsackSolver when the residual capacity grows,
/// and its parameter dblReopt read by name

void test_dp_restart( void )
{
 // the item 2, fixed to 1, leaves capacity 3: the item 0 is preprocessed as
 // too heavy, and the labels up to the item 2 only hold the weights up to 3
 Inst in;
 in.C = 10;
 in.W = { 8 , 2 , 7 };
 in.P = { 10 , 1 , 0 };
 in.I.assign( 3 , true );
 in.fxd = { 0 , 0 , 2 };
 auto b = build( in );
 auto slv = attach( b );
 solve_all( b , slv , "before the lighter fixed item" );

 // the item 2 gets lighter by a Subset: the capacity grows to 10 and the
 // item 0 fits again, which a restart from the item 2 would miss
 std::vector< double > w = { 0 };
 b->chg_weights( Block::MF_dbl_sp( w ) , Block::Subset{ 2 } );
 solve_all( b , slv , "a fixed item lighter by a Subset" );

 // the same by a Range, after making it heavy again
 w = { 7 };
 b->chg_weights( Block::MF_dbl_sp( w ) , Block::Range( 2 , 3 ) );
 solve_all( b , slv , "a fixed item heavier by a Range" );
 w = { 1 };
 b->chg_weights( Block::MF_dbl_sp( w ) , Block::Range( 2 , 3 ) );
 solve_all( b , slv , "a fixed item lighter by a Range" );

 // an item preprocessed to 1 (nonpositive weight, nonnegative profit) that
 // gets lighter by a Subset
 b->unfix_x( 2 );
 w = { -1 };
 b->chg_weights( Block::MF_dbl_sp( w ) , Block::Subset{ 2 } );
 solve_all( b , slv , "an item preprocessed to 1" );
 w = { -3 };
 b->chg_weights( Block::MF_dbl_sp( w ) , Block::Subset{ 2 } );
 solve_all( b , slv , "an item preprocessed to 1 lighter by a Subset" );

 // dblReopt by name, its name and its default, and the Solution that does
 // not go through the Variable
 for( auto & s : slv )
  if( auto dp = dynamic_cast< DPBinaryKnapsackSolver * >( s.s ) ) {
   const auto r = dp->get_dbl_par( "dblReopt" );
   check( ( r >= 0 ) && ( r <= 1 ) , s.name + ": dblReopt by name is " +
	  str( r ) );
   const auto idx = DPBinaryKnapsackSolver::dblReopt;
   check( dp->dbl_par_idx2str( idx ) == "dblReopt" , s.name +
	  ": dblReopt has no name" );
   check( dp->get_dflt_dbl_par( idx ) == 0 , s.name +
	  ": the default of dblReopt is not 0" );
   check( dp->is_get_Solution_physical() , s.name +
	  ": get_Solution() is said to go through the Variable" );
   }

 b->unregister_Solvers( true );
 delete b;
 }

void test_reopt_outcome( void )
{
 // two efficient items fill the capacity, the third one is the break item
 Inst in;
 in.C = 2;
 in.W = { 1 , 1 , 2 };
 in.P = { 10 , 10 , 1 };
 in.I.assign( 3 , true );
 in.fxd.assign( 3 , 0 );
 auto b = build( in );
 auto slv = reopt_levels( b );
 solve_levels( slv , 20 , { 0 , 0 , 0 } , "the first solve" );

 // a taken item gains profit: no solve at all, no suspect item
 auto chg = [ & ]( Index i , double p , double z ,
		   const std::vector< int > & outcome ,
		   const std::string & what ) {
  std::vector< double > P = { b->get_Profit( 0 ) , b->get_Profit( 1 ) ,
			      b->get_Profit( 2 ) };
  P[ i ] = p;
  b->chg_profits( Block::MF_dbl_sp( P ) , Block::Range( 0 , 3 ) );
  solve_levels( slv , z , outcome , what );
  };
 chg( 0 , 11 , 21 , { 2 , 2 , 2 } , "a taken item gaining profit" );

 // the third item gains a little: a suspect, which the Lagrangian bound
 // with the multiplier of the break item clears (it stays at 21)
 chg( 2 , 2 , 21 , { 3 , 3 , 3 } , "an untaken item gaining a little" );

 // the third item gains a lot: the bound cannot clear it, and the optimum
 // becomes the third item alone
 chg( 2 , 30 , 30 , { 1 , 1 , 1 } ,
      "an untaken item gaining enough to enter" );

 b->unregister_Solvers( true );
 delete b;

 // the capacity: one no larger that the previous solution still fits needs
 // no solve, one it does not fit or a larger one needs a solve
 in.C = 3;
 in.P = { 10 , 10 , 1 };
 b = build( in );
 slv = reopt_levels( b );
 solve_levels( slv , 20 , { 0 , 0 , 0 } , "the first solve" );
 auto cap = [ & ]( double C , double z , const std::vector< int > & outcome ,
		   const std::string & what ) {
  b->chg_capacity( C );
  solve_levels( slv , z , outcome , what );
  };
 cap( 2 , 20 , { 2 , 2 , 2 } , "a smaller capacity the solution fits" );
 cap( 1 , 10 , { 1 , 1 , 1 } , "a capacity the solution does not fit" );
 cap( 3 , 20 , { 1 , 1 , 1 } , "a larger capacity" );

 b->unregister_Solvers( true );
 delete b;

 // the weights: an untaken item losing weight is a suspect, which the bound
 // may clear, a taken item gaining weight is fine while the solution fits,
 // a taken item losing weight needs a solve
 in.C = 3;
 in.W = { 1 , 1 , 3 };
 b = build( in );
 slv = reopt_levels( b );
 solve_levels( slv , 20 , { 0 , 0 , 0 } , "the first solve" );
 auto wgt = [ & ]( Index i , double w , double z ,
		   const std::vector< int > & outcome ,
		   const std::string & what ) {
  std::vector< double > W = { b->get_Weight( 0 ) , b->get_Weight( 1 ) ,
			      b->get_Weight( 2 ) };
  W[ i ] = w;
  b->chg_weights( Block::MF_dbl_sp( W ) , Block::Range( 0 , 3 ) );
  solve_levels( slv , z , outcome , what );
  };
 wgt( 2 , 2 , 20 , { 3 , 3 , 3 } , "an untaken item losing a little weight" );
 wgt( 0 , 2 , 20 , { 2 , 2 , 2 } ,
      "a taken item gaining weight, still fitting" );
 wgt( 2 , 1 , 20 , { 3 , 3 , 3 } , "an untaken item losing more weight" );
 wgt( 0 , 1 , 21 , { 1 , 1 , 1 } , "a taken item losing weight" );

 b->unregister_Solvers( true );
 delete b;

 // the Martello-Toth bound of intReopt 4 and 5: the optimum takes the last
 // three items (21), the first one gains profit, and the Lagrangian bound
 // with it taken (25) cannot clear it while the Martello-Toth one (21) can;
 // with more profit it enters the optimum, and neither bound may clear it
 in.C = 10;
 in.W = { 5 , 5 , 2 , 2 };
 in.P = { 8 , 11 , 8 , 2 };
 in.I.assign( 4 , true );
 in.fxd.assign( 4 , 0 );
 b = build( in );
 slv = reopt_levels( b );
 solve_levels( slv , 21 , { 0 , 0 , 0 } , "the first solve" );
 auto mt = [ & ]( double p , double z , const std::vector< int > & outcome ,
		  const std::string & what ) {
  std::vector< double > P = { p , 11 , 8 , 2 };
  b->chg_profits( Block::MF_dbl_sp( P ) , Block::Range( 0 , 4 ) );
  solve_levels( slv , z , outcome , what );
  };
 mt( 10 , 21 , { 1 , 4 , 4 } , "an item only Martello-Toth clears" );
 mt( 14 , 25 , { 1 , 1 , 1 } , "an item no bound may clear" );

 b->unregister_Solvers( true );
 delete b;

 // the fixings, as at the nodes of a branch-and-bound: the second item fixed
 // at its value in the optimum (21) changes the core but not the optimum,
 // unfixed it is a suspect item that the Lagrangian bound clears, fixed
 // against the optimum it makes it infeasible (18); intReopt 3 and 4, which
 // need the same core, solve each time, while 5 certifies the first two
 b = build( in );
 slv = reopt_levels( b );
 solve_levels( slv , 21 , { 0 , 0 , 0 } , "the first solve" );
 auto fx = [ & ]( int how , double z , const std::vector< int > & outcome ,
		  const std::string & what ) {
  if( how < 0 )
   b->unfix_x( 1 );
  else
   b->fix_x( how == 1 , 1 );
  solve_levels( slv , z , outcome , what );
  };
 fx( 1 , 21 , { 1 , 1 , 2 } , "an item fixed at its optimal value" );
 fx( -1 , 21 , { 1 , 1 , 3 } , "the item unfixed" );
 fx( 0 , 18 , { 1 , 1 , 1 } , "an item fixed against the optimum" );

 b->unregister_Solvers( true );
 delete b;
 }

/// the two children of branch() cover the relaxation, then undo

void test_branch( void )
{
 Inst in;
 in.C = 10;
 in.W = { 5 , 4 , 6 , 3 , 2 };
 in.P = { 8 , 6 , 9 , 4 , 1 };
 in.I.assign( 5 , true );
 // each greedy relaxation of BSPar-relax.txt, one at a time
 for( Index k = 0 ; k < 2 ; ++k ) {
  auto b = build( in );
  bsc( "BSPar-relax.txt" )->apply( b );
  auto s = *std::next( b->get_registered_solvers().begin() , k );
  const std::string cls = s->classname() + " " + std::to_string( k + 1 );
  check( s->get_int_par( s->int_par_str2idx( "intIncremental" ) ) == int( k ) ,
         cls + ": intIncremental is not the one of BSPar-relax.txt" );
  auto rs = dynamic_cast< RelaxationSolver * >( s );
  assert( rs );
  check( s->compute() == Solver::kOK , cls + ": the root does not solve" );
  const double root = s->get_var_value();

  auto children = rs->branch();
  check( children.size() == 2 , cls + ": not two children" );
  double best = - INFINITY;
  for( Index c = 0 ; c < children.size() ; ++c ) {
   auto chg = dynamic_cast< BinaryKnapsackBlockChange * >( children[ c ] );
   if( ! check( chg && ( chg->type() == BinaryKnapsackBlockChange::eFixX ) &&
                ( chg->num_items() == 1 ) ,
                cls + ": a child is not a fixing" ) )
    continue;
   Inst ch = in;
   ch.fxd.assign( in.n() , 0 );
   ch.fxd[ chg->item( 0 ) ] = chg->data()[ 0 ] ? 2 : 1;

   auto undo = rs->apply( children[ c ] , true );
   check( s->compute() == Solver::kOK , cls + ": a child does not solve" );
   const double v = s->get_var_value();
   check( close( v , optimum( ch , true ) ) , cls + ": child " +
          std::to_string( c ) + " is worth " + str( v ) + ", not " +
          str( optimum( ch , true ) ) );
   check( v <= root + tol , cls + ": a child beats its root" );
   best = std::max( best , optimum( ch ) );
   check( read( *b ).fxd == std::vector< unsigned char >( in.n() , 0 ) ,
          cls + ": the fixing of the child reaches the Block" );

   rs->apply( undo );
   delete undo;
   check( s->compute() == Solver::kOK , cls + ": the root does not solve "
          "again" );
   check( close( s->get_var_value() , root ) , cls + ": the undo does not "
          "bring the root back" );
   }
  for( auto c : children )
   delete c;

  // the optimum is in one of the two children
  check( close( best , optimum( in ) ) , cls + ": the children lose the "
         "optimum" );
  b->unregister_Solvers( true );
  delete b;
  }
 }

/// the exact Solver run at once in several threads, each on its own Block
/** As the components of a Block solved by a parallel Solver are: whatever
 * state a Solver keeps outside of its object (that of the external code it
 * calls, as COMBO) has to be one per thread. Each thread solves every
 * instance, starting from a different one, with every exact Solver; the
 * optima are found before by enumeration, in this thread. */

void test_concurrent( void )
{
 std::mt19937 rg( 29 );
 std::vector< Inst > inst;
 std::vector< double > opt;
 for( int k = 0 ; k < 60 ; ++k ) {
  inst.push_back( random_inst( rg , 6 + k % 9 , 1 , 40 , 1 , 60 , 0 , 0 ,
                               k % 2 ) );
  opt.push_back( optimum( inst.back() ) );
  }

 // the Blocks, with their Solver attached here: only compute() is called
 // in the threads
 const int nt = 4;
 std::vector< BinaryKnapsackBlock * > blk( nt );
 for( auto & b : blk ) {
  b = new BinaryKnapsackBlock();
  bsc( "BSPar-exact.txt" )->apply( b );
  for( std::string x : { "RECORD" , "COMBO" } )
   if( Solver::has_Solver( x + "BinaryKnapsackSolver" ) )
    bsc( "BSPar-" + x + ".txt" )->apply( b );
  }

 std::vector< std::vector< std::string > > bad( nt );
 std::vector< std::thread > th;
 for( int t = 0 ; t < nt ; ++t )
  th.emplace_back( [ & , t ]() {
   auto b = blk[ t ];
   const auto slv = registered( b );
   for( int r = 0 ; r < 3 ; ++r )
    for( std::size_t h = 0 ; h < inst.size() ; ++h ) {
     const auto k = ( h + 15 * t ) % inst.size();
     const Inst & in = inst[ k ];
     b->load( in.n() , in.C , in.W , in.P , in.I , in.fxd );
     b->set_objective_sense( in.max );
     for( auto & sl : slv ) {
      const std::string who = "thread " + std::to_string( t ) +
       ", instance " + std::to_string( k ) + ", " + sl.name;
      try {
       const int status = sl.s->compute( false );
       if( status != Solver::kOK )
        bad[ t ].push_back( who + ": status " + std::to_string( status ) );
       else
        if( ! close( sl.s->get_var_value() , opt[ k ] ) )
         bad[ t ].push_back( who + ": value " +
                             str( sl.s->get_var_value() ) + ", not " +
                             str( opt[ k ] ) );
       }
      catch( std::exception & e ) {
       bad[ t ].push_back( who + ": compute() throws " + e.what() );
       }
      }
     }
   } );
 for( auto & x : th )
  x.join();

 for( auto b : blk ) {
  b->unregister_Solvers( true );
  delete b;
  }

 for( auto & v : bad )
  for( auto & w : v )
   check( false , w );
 }

}  // namespace

/*--------------------------------------------------------------------------*/
/*--------------------------------- MAIN -----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( void )
{
 const std::vector< std::pair< std::string , std::function< void() > > >
  cases = {
  { "random instances" , test_random } ,
  { "a new instance in a locked Block" , test_load_locked } ,
  { "compute() and the lock of the Block" , test_compute_locked } ,
  { "capacity 0" , test_capacity_zero } ,
  { "every item above the capacity" , test_all_too_heavy } ,
  { "every item fitting" , test_all_fit } ,
  { "items of weight 0" , test_zero_weights } ,
  { "negative data" , test_negative } ,
  { "no items" , test_no_items } ,
  { "fixed items" , test_fixed } ,
  { "objective sense" , test_sense } ,
  { "reoptimization" , test_reoptimization } ,
  { "what the Modification change" , test_changes } ,
  { "abstract Modification" , test_abstract_modifications } ,
  { "what each reader gets" , test_concern } ,
  { "abstract representation" , test_abstract_representation } ,
  { "feasibility" , test_feasibility } ,
  { "netCDF round trip" , test_netcdf } ,
  { "the Change, by netCDF and applied" , test_change_netcdf } ,
  { "R3 copy" , test_R3_copy } ,
  { "fractional weights" , test_fractional_weights } ,
  { "rounding of the bounds" , test_rounding } ,
  { "reuse of the previous solve" , test_reopt_outcome } ,
  { "restart when the capacity grows" , test_dp_restart } ,
  { "branching" , test_branch } ,
  { "Solver in several threads" , test_concurrent } };

 for( auto & [ name , f ] : cases ) {
  const int before = failures;
  try {
   f();
   }
  catch( std::exception & e ) {
   check( false , name + ": exception " + e.what() );
   }
  std::cout << ( failures == before ? "OK  " : "KO  " ) << name << std::endl;
  }

 if( shared_block ) {
  shared_block->unregister_Solvers( true );
  delete shared_block;
  }

 if( failures ) {
  std::cout << failures << " checks failed" << std::endl;
  return( 1 );
  }

 std::cout << "All tests passed!!" << std::endl;
 return( 0 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------------- End File test.cpp ---------------------------*/
/*--------------------------------------------------------------------------*/
