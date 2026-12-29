/*--------------------------------------------------------------------------*/
/*---------------------- File BinaryKnapsackBlock.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the *concrete* class BinaryKnapsackKBlock, which
 * implements the Block concept for a Knapsack problem with linear objective
 * and both integer and continuous variables.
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
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "BinaryKnapsackBlock.h"

#include <numeric>

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*-------------------------------- TYPES -----------------------------------*/
/*--------------------------------------------------------------------------*/

using Index = Block::Index;
using c_Index = Block::c_Index;

using Range = Block::Range;
using c_Range = Block::c_Range;

using Subset = Block::Subset;
using c_Subset = Block::c_Subset;

/*--------------------------------------------------------------------------*/
/*-------------------------------- FUNCTIONS -------------------------------*/
/*--------------------------------------------------------------------------*/
// returns true if two vectors differ, one of them being given as a base
// vector and a subset of indices

template< typename T , class It >
static bool is_equal( std::vector< T > & vec , c_Subset & nms , It cmp ,
                      Index n_max )
{
 for( auto nm : nms ) {
  if( nm >= n_max )
   throw( std::invalid_argument( "invalid name in nms" ) );
  if( vec[ nm ] != *(cmp++) )
   return( false );
  }

 return( true );
 }

/*--------------------------------------------------------------------------*/
// copys one vector to a given subset of another

template< typename T , class It >
static void copyidx( std::vector< T > & vec , c_Subset & nms , It cpy )
{
 for( auto nm : nms )
  vec[ nm ] = *(cpy++);
 }

/*--------------------------------------------------------------------------*/

static LinearFunction * LF( Function * f )
{
 return( static_cast< LinearFunction * >( f ) );
 }

/*--------------------------------------------------------------------------*/
// what a Modification of the given type changes when the values of vec at
// the indices of nms become those from nw on: which way they go is known
// [see BinaryKnapsackBlockMod::changes_of()]

template< class It , class Idx >
static Modification::ModConcern moved( int type ,
                                       const std::vector< double > & vec ,
                                       const Idx & nms , It nw )
{
 bool up = false;
 bool down = false;
 for( auto nm : nms ) {
  const double v = *(nw++);
  up |= v > vec[ nm ];
  down |= v < vec[ nm ];
  }
 return( BinaryKnapsackBlockMod::changes_of( type , up , down ) );
 }

/*--------------------------------------------------------------------------*/
// the same for the indices of a Range

template< class It >
static Modification::ModConcern moved( int type ,
                                       const std::vector< double > & vec ,
                                       Block::Range rng , It nw )
{
 std::vector< Index > nms( rng.second - rng.first );
 std::iota( nms.begin() , nms.end() , rng.first );
 return( moved( type , vec , nms , nw ) );
 }

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register BinaryKnapsackBlock to the Block factory
SMSpp_insert_in_factory_cpp_1( BinaryKnapsackBlock );

// register BinaryKnapsackSolution to the Solution factory
SMSpp_insert_in_factory_cpp_1( BinaryKnapsackSolution );

// register BinaryKnapsackChange to the Change factory
SMSpp_insert_in_factory_cpp_1( BinaryKnapsackBlockChange );

// register BinaryKnapsackRngdChange to the Change factory
SMSpp_insert_in_factory_cpp_1( BinaryKnapsackBlockRngdChange );

// register BinaryKnapsackChange to the Change factory
SMSpp_insert_in_factory_cpp_1( BinaryKnapsackBlockSbstChange );

/*--------------------------------------------------------------------------*/
/*-------------------- METHODS OF BinaryKnapsackBlock ----------------------*/
/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::load( Index n , double Capacity , 
                                const std::vector< double > & Weights , 
                                const std::vector< double > & Profits ,
                                const std::vector< bool > & Integrality ,
                                const std::vector< unsigned char > fxd )
{
 // sanity checks 

 if( Weights.size() != n )
  throw( std::invalid_argument( "BinaryKnapsackBlock::load: "
                                "vector of Weights of the wrong size" ) );

 if( Profits.size() != n )
  throw( std::invalid_argument( "BinaryKnapsackBlock::load: "
                                "vector of Profits of the wrong size" ) );
 
 if( ( ! Integrality.empty() ) && ( Integrality.size() != n ) )
  throw( std::invalid_argument( "BinaryKnapsackBlock::load: "
                                "vector of Integrality of the wrong size" ) );
 
 // call load( , , && , && , && ) on newly constructed copies
 load( n , Capacity , std::vector< double >( Weights ) ,
       std::vector< double >( Profits ) ,
       std::vector< bool >( Integrality ) ,
       std::vector< unsigned char >( fxd ) );

 } // end( BinaryKnapsackBlock::load( memory ) )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::load( Index n , double Capacity , 
                                std::vector< double > && Weights , 
                                std::vector< double > && Profits ,
                                std::vector< bool > && Integrality ,
                                std::vector< unsigned char > && fxd )
{
 // sanity checks 

 if( Weights.size() != n )
  throw( std::invalid_argument( "BinaryKnapsackBlock::load: "
                                "vector of Weights of the wrong size" ) );

 if( Profits.size() != n )
  throw( std::invalid_argument( "BinaryKnapsackBlock::load: "
                                "vector of Profits of the wrong size" ) );

 if( ( ! Integrality.empty() ) && ( Integrality.size() != n ) )
   throw( std::invalid_argument( "BinaryKnapsackBlock::load: "
                                 "vector of Integrality of the wrong size" ) );

 // erase previous instance, if any
 if( get_NItems() )
  guts_of_destructor();

 /*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - */

 f_C = Capacity;
 v_W = std::move( Weights );  
 v_P = std::move( Profits );

 if( Integrality.empty() ) 
  v_I.assign( n , true );
 else 
  v_I = std::move( Integrality );

 countCont = std::count( v_I.begin() , v_I.end() , false );
 
 if( fxd.empty() )
  v_fxd.assign( n , 0 ); // all the variables are not fixed
 else
  v_fxd = std::move( fxd );
 
 generate_abstract_variables();

 // reset conditional bounds
 f_cond_lower = -Inf< double >();
 f_cond_upper = Inf< double >();

 // Modification
 if( anyone_there() )
  add_Modification( std::make_shared< NBModification >( this ) );

 }  // end( BinaryKnapsackBlock::load( memory ) )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::load( std::istream & input , char frmt )
{
 // erase previous instance, if any
 if( get_NItems() )
  guts_of_destructor();

 // read problem data
 Index n;
 if( ! ( input >> eatcomments >> n ) )
  throw( std::invalid_argument(
          "BinaryKnapsackBlock::load: error reading number of items" ) );

 v_W.resize( n );
 v_P.resize( n );
 v_I.assign( n , true );
 v_fxd.assign( n , 0 ); // all the variables are not fixed

 if( frmt == 'P' ) {
  // Pisinger/Jooken knapsack benchmark format: after n, one line per item
  //  "<index> <profit> <weight>", and the Capacity on the last line
  for( Index i = 0 ; i < n ; ++i ) {
   Index idx;
   if( ! ( input >> eatcomments >> idx >> v_P[ i ] >> v_W[ i ] ) )
    throw( std::invalid_argument(
                   "BinaryKnapsackBlock::load: error reading item" ) );
   }

  if( ! ( input >> eatcomments >> f_C ) )
   throw( std::invalid_argument(
                   "BinaryKnapsackBlock::load: error reading Capacity" ) );
  }
 else {
  // native format: Capacity, then all Weights, then all Profits, then the
  // optional Integrality
  if( ! ( input >> eatcomments >> f_C ) )
   throw( std::invalid_argument(
                   "BinaryKnapsackBlock::load: error reading Capacity" ) );

  for( Index i = 0 ; i < n ; ++i )
   if( ! ( input >> eatcomments >> v_W[ i ] ) )
    throw( std::invalid_argument(
                   "BinaryKnapsackBlock::load: error reading Weights" ) );

  for( Index i = 0 ; i < n ; ++i )
   if( ! ( input >> eatcomments >> v_P[ i ] ) )
    throw( std::invalid_argument(
                   "BinaryKnapsackBlock::load: error reading Profits" ) );

  input >> eatcomments;
  if( ! input.eof() )
   for( Index i = 0 ; i < n ; ++i ) {
    input >> eatcomments;
    if( ! ( ( bool ) input >> v_I[ i ] ) )
     throw( std::invalid_argument(
      "BinaryKnapsackBlock::load: error reading Integrality Constraints" ) );
    }
  }

 generate_abstract_variables();

 // Modification- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 if( anyone_there() )
  add_Modification( std::make_shared< NBModification >( this ) );

 } // end( BinaryKnapsackBlock::load( istream ) )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::deserialize( const netCDF::NcGroup & group )
{
 // erase previous instance, if any
 if( get_NItems() )
  guts_of_destructor();

 // read problem data 
 netCDF::NcDim ni = group.getDim( "NItems" );
 if( ni.isNull() )
  throw( std::logic_error( "BinaryKnapsackBlock::deserialize: "
                           "NItems dimension is required" ) );
 Index n = ni.getSize();

 netCDF::NcDim c = group.getDim( "Capacity" );
 if( c.isNull() )
  throw( std::logic_error( "BinaryKnapsackBlock::deserialize: "
                           "Capacity is required" ) );
 f_C = c.getSize();

 netCDF::NcVar w = group.getVar( "Weights" );
 if( w.isNull() )
  throw( std::logic_error( "BinaryKnapsackBlock::deserialize: "
                           "Weights are required" ) );
 
 v_W.resize( n );
 w.getVar( v_W.data() );

 netCDF::NcVar p = group.getVar( "Profits" );
 if( p.isNull() )
  throw( std::logic_error( "BinaryKnapsackBlock::deserialize: "
                           "Profits are required" ) );
 
 v_P.resize( n );
 p.getVar( v_P.data() );
 
 netCDF::NcVar i = group.getVar( "Integrality" );

 v_I.resize( n );
 if( i.isNull() )
  std::fill( v_I.begin() , v_I.end() , true );
 else {
  std::vector< unsigned char > tmpI( v_I.size() );
  i.getVar( tmpI.data() );
  for( Index i = 0 ; i < v_I.size() ; ++i )
   v_I[ i ] = ( tmpI[ i ] != 0 );
  }
 
 countCont = std::count( v_I.begin() , v_I.end() , false );

 // the sense of the objective, maximization unless the file says otherwise,
 // which is what a file written before this attribute existed means
 netCDF::NcGroupAtt s = group.getAtt( "Sense" );
 if( s.isNull() )
  f_sense = true;
 else {
  int sense;
  s.getValues( &sense );
  f_sense = ( sense != 0 );
  }

 v_fxd.assign( n , 0 ); // all the variables are not fixed

 generate_abstract_variables();

 // reset conditional bounds
 f_cond_lower = -Inf< double >();
 f_cond_upper = Inf< double >();

 // call the method of Block
 // inside this the NBModification, the "nuclear option",  is issued
 Block::deserialize( group );

 }  // end( BinaryKnapsackBlock::deserialize )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::generate_abstract_variables( Configuration * stvv )
{
 if( AR & HasVar )  // the variables are there already
  return;           // nothing to do
 
 if( ! get_NItems() )
  return;

 v_x.resize( get_NItems() );
 
 for( Index i = 0 ; i < get_NItems() ; ++i ) {
  if( v_I[ i ] )
   v_x[ i ].set_type( ColVariable::kBinary , eNoBlck );
  else
   v_x[ i ].set_type( ColVariable::kPosUnitary , eNoBlck ); 

  // an item fixed in the data is fixed in its ColVariable too, which is
  // where whoever reads the Block finds the value it is fixed to
  if( v_fxd[ i ] ) {
   v_x[ i ].set_value( v_fxd[ i ] == 2 ? 1 : 0 );
   v_x[ i ].is_fixed( true , eNoMod );
   }
  }

 add_static_variable( v_x , "x_knapsack" );

 AR |= HasVar;

 } // end( BinaryKnapsackBlock::generate_abstract_variables )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::generate_abstract_constraints(Configuration * stcc)
{
 if( AR & HasCns )  // the constraint is there already
  return;           // nothing to do

 if( ! get_NItems() )
  return;

 LinearFunction::v_coeff_pair w( get_NItems() );
 for( Index i = 0 ; i < get_NItems() ; i++ ) {
  w[ i ].first = &v_x[ i ];
  w[ i ].second = v_W[ i ];
  }

 f_cnst.set_function( new LinearFunction( std::move( w ) , 0 ) , eNoBlck );
 f_cnst.set_rhs( f_C );
 f_cnst.set_lhs( -Inf< double >() );
 
 add_static_constraint( f_cnst );

 if( ( ! stcc ) && f_BlockConfig )
  stcc = f_BlockConfig->f_static_constraints_Configuration;
 f_form = 0;
 if( auto sci = dynamic_cast< SimpleConfiguration< int > * >( stcc ) )
  f_form = sci->f_value;
 if( ( f_form < 0 ) || ( f_form > 3 ) )
  throw( std::invalid_argument( "BinaryKnapsackBlock::generate_abstract_"
                                "constraints: invalid formulation" ) );
 if( f_form )
  af_generate();

 AR |= HasCns;

 } // end( BinaryKnapsackBlock::generate_abstract_constraints )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::generate_objective( Configuration * objc )
{
 if( AR & HasObj )  // the objective is there already
  return;           // nothing to do 

 if( ! get_NItems() )
  return;

 LinearFunction::v_coeff_pair p( get_NItems() );
 for( Index i = 0 ; i < get_NItems() ; i++ ) {
  p[ i ].first = &v_x[ i ];
  p[ i ].second = v_P[ i ];
  }

 LinearFunction * obj = new LinearFunction( std::move( p ) , 0 );
 f_obj.set_function( obj , eNoMod );
 f_obj.set_sense( f_sense ? Objective::eMax : Objective::eMin , eNoMod );
 set_objective( & f_obj , eNoMod );
 
 AR |= HasObj;

 } // end( BinaryKnapsackBlock::generate_objective )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::generate_dynamic_variables( Configuration * dyvv )
{
 if( ( f_form < 2 ) || ( ! ( AR & HasCns ) ) )
  return;

 if( f_form == 3 ) {  // the restricted arc-flow formulation starts now
  for( auto & c : v_af_link )
   c.relax( false , eNoBlck );
  af_start( eNoBlck );
  f_form = 2;
  }

 if( ( ! dyvv ) && f_BlockConfig )
  dyvv = f_BlockConfig->f_dynamic_variables_Configuration;

 // the solutions of least penalty that differ from the best one in an item
 if( auto scd = dynamic_cast< SimpleConfiguration< double > * >( dyvv ) ) {
  if( ( scd->f_value <= 0 ) || ( scd->f_value > 1 ) )
   throw( std::invalid_argument( "BinaryKnapsackBlock::generate_dynamic_"
                                 "variables: invalid fraction" ) );
  af_add_paths( af_penalty_paths( scd->f_value ) , eNoBlck );
  return;
  }

 // those and the best paths through the arcs of reduced cost <= eps
 if( auto scp = dynamic_cast<
      SimpleConfiguration< std::pair< double , double > > * >( dyvv ) ) {
  const auto [ frac , eps ] = scp->f_value;
  if( ( frac < 0 ) || ( frac > 1 ) || ( eps < 0 ) )
   throw( std::invalid_argument( "BinaryKnapsackBlock::generate_dynamic_"
                                 "variables: invalid fraction or eps" ) );
  af_add_paths( af_penalty_paths( frac , eps ) , eNoBlck );
  return;
  }

 // the same, with at most a fraction of eps paths, or only once the
 // penalty paths bring no new arc
 if( auto scv = dynamic_cast<
      SimpleConfiguration< std::vector< double > > * >( dyvv ) ) {
  const auto & v = scv->f_value;
  if( ( v.size() < 2 ) || ( v.size() > 4 ) || ( v[ 0 ] < 0 ) ||
      ( v[ 0 ] > 1 ) || ( v[ 1 ] < 0 ) )
   throw( std::invalid_argument( "BinaryKnapsackBlock::generate_dynamic_"
                                 "variables: invalid fraction or eps" ) );
  af_add_paths( af_penalty_paths( v[ 0 ] , v[ 1 ] ,
                                  v.size() > 2 ? v[ 2 ] : 0 ,
                                  ( v.size() > 3 ) && ( v[ 3 ] != 0 ) ) ,
                eNoBlck );
  return;
  }

 int nbr = 0;
 if( auto sci = dynamic_cast< SimpleConfiguration< int > * >( dyvv ) )
  nbr = sci->f_value;
 if( ( nbr < 0 ) || ( nbr > 3 ) )
  throw( std::invalid_argument( "BinaryKnapsackBlock::generate_dynamic_"
                                "variables: invalid Configuration" ) );

 // the solutions whose neighbours are added, and the paths added as they are
 std::vector< std::vector< bool > > sols;
 std::vector< std::vector< bool > > paths;
 if( nbr == 2 )
  sols.assign( s_af_sol.begin() , s_af_sol.end() );
 else {
  if( nbr == 3 )  // those into which the flow decomposes
   paths = sols = af_flow_paths();
  std::vector< bool > x( get_NItems() );
  bool sol = true;
  for( Index i = 0 ; i < get_NItems() ; ++i ) {
   const double v = v_x[ i ].get_value();
   if( std::abs( v - std::round( v ) ) > 1e-6 ) {
    sol = false;  // not a solution, hence no path
    break;
    }
   x[ i ] = ( v > 0.5 );
   }
  if( sol ) {
   paths.push_back( x );
   if( nbr == 1 )
    sols.push_back( std::move( x ) );
   }
  }

 for( const auto & x : sols )  // the solutions that differ in one item
  for( Index i = 0 ; i < get_NItems() ; ++i )
   if( ! v_fxd[ i ] ) {
    paths.push_back( x );
    paths.back()[ i ] = ! x[ i ];
    }

 if( ! paths.empty() )
  af_add_paths( paths , eNoBlck );

 }  // end( BinaryKnapsackBlock::generate_dynamic_variables )

/*--------------------------------------------------------------------------*/
/*--------------------- Methods for checking the Block ---------------------*/
/*--------------------------------------------------------------------------*/

bool BinaryKnapsackBlock::is_feasible( bool useabstract , 
                                       Configuration * fsbc )
{
 double eps = DefaultFeasTol;
 bool rel_viol = true;

 // the tolerance, and whether it is relative, out of a Configuration;
 // false if it does not carry them
 auto extract_parameters = [ & eps , & rel_viol ]( Configuration * c )
  -> bool {
  if( auto tc = dynamic_cast< SimpleConfiguration< double > * >( c ) ) {
   eps = tc->f_value;
   return( true );
   }
  if( auto tc = dynamic_cast<
       SimpleConfiguration< std::pair< double , int > > * >( c ) ) {
   eps = tc->f_value.first;
   rel_viol = tc->f_value.second;
   return( true );
   }
  return( false );
  };

 if( ( ! extract_parameters( fsbc ) ) && f_BlockConfig )
  extract_parameters( f_BlockConfig->f_is_feasible_Configuration );

 // first check bound constraints, for which only one way is available
 if( ! ColVariable::is_feasible( v_x , eps ) )
  return( false );

 // now check the knapsack constraint

 if( useabstract && ( AR & HasCns ) )
  // do it using the abstract representation, if there is any
  return( RowConstraint::is_feasible( f_cnst , eps , rel_viol ) );

 // do it using the physical representation
 double tot_weight = 0; 
 for( Index i = 0 ; i < v_W.size() ; ++i )    // check fixed variables?
  tot_weight += v_W[ i ] * get_x( i ); 

 return( tot_weight - f_C <=
	 ( rel_viol ? eps * std::max( double( 1 ) , std::abs( f_C ) ) :
	   eps ) );

 } // end( BinaryKnapsackBlock::is_feasible )

/*--------------------------------------------------------------------------*/

bool BinaryKnapsackBlock::is_sol_feasible( Solution * sol ,
					   Configuration * fsbc )
{
 auto ksol = dynamic_cast< BinaryKnapsackSolution * >( sol );
 if( ! ksol )
  throw( std::invalid_argument( "BinaryKnapsackBlock::is_sol_feasible: the "
				"Solution is not a BinaryKnapsackSolution" ) );

 // the feasible region is a subset of the unit cube, hence it has no rays
 if( ksol->is_direction() )
  return( false );

 auto & x = ksol->get_x();
 if( x.size() < get_NItems() )  // it holds no solution of this problem
  return( false );

 // the data of the problem is what the solution is checked against, as the
 // physical part of is_feasible() does with the values of the Variable
 double tot_weight = 0;
 for( Index i = 0 ; i < get_NItems() ; ++i ) {
  const double xi = x[ i ];

  if( ( xi < 0 ) || ( xi > 1 ) )
   return( false );

  if( ( i < v_I.size() ) && v_I[ i ] && ( xi != 0 ) && ( xi != 1 ) )
   return( false );

  if( i < v_fxd.size() )
   if( ( ( v_fxd[ i ] == 1 ) && ( xi != 0 ) ) ||
       ( ( v_fxd[ i ] == 2 ) && ( xi != 1 ) ) )
    return( false );

  tot_weight += v_W[ i ] * xi;
  }

 return( tot_weight <= f_C );

 } // end( BinaryKnapsackBlock::is_sol_feasible )

/*--------------------------------------------------------------------------*/

bool BinaryKnapsackBlock::is_empty( bool useabstract , Configuration * optc )
{
 // check if there are fixed variables and compute the residual capacity
 
 double C = f_C;
 for( Index i = 0 ; i < get_NItems() ; ++i )
  if( v_x[ i ].is_fixed()  && v_x[ i ].get_value() )
   C -= v_W[ i ]; 

 if( C >= 0 )
  return( false );    
 
 double neg_weights = 0;

 for( Index i = 0 ; i < get_NItems() ; ++i ) {
  if( is_fixed( i ) )
   continue; 

  if( v_W[ i ] < 0 ) {
   neg_weights += v_W[ i ];
   
   if( neg_weights <= C )
    return( false );
   }
  }

 return( true );
 }

/* -------------------------------------------------------------------------*/
/*------------------------- Methods for R3 Blocks --------------------------*/
/*--------------------------------------------------------------------------*/

Block * BinaryKnapsackBlock::get_R3_Block( Configuration * r3bc ,
             Block * base , Block * father )
{
 if( r3bc != nullptr )
  throw( std::invalid_argument( "BinaryKnapsackBlock::get_R3_Block: "
                                "non-nullptr R3B Configuration" ) );

 BinaryKnapsackBlock * BKB;
 if( base ) {
  BKB = dynamic_cast< BinaryKnapsackBlock * >( base );
  if( ! BKB )
   throw( std::invalid_argument( "BinaryKnapsackBlock::get_R3_Block: "
                                 "base is not a BinaryKnapsackBlock" ) );
  }
 else
  BKB = new BinaryKnapsackBlock( father );

 BKB->load( get_NItems() , f_C , v_W , v_P , v_I , v_fxd );
 BKB->set_objective_sense( f_sense );

 return( BKB );

 }  // end( BinaryKnapsackBlock::get_R3_Block )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::map_back_solution( Block * R3B , 
                                             Configuration * r3bc , 
                                             Configuration * solc )
{
 BinaryKnapsackBlock * BKB = dynamic_cast< BinaryKnapsackBlock * >( R3B );
 if( ! BKB )
  throw( std::invalid_argument( "BinaryKnapsackBlock::map_back_solution: "
                                "R3B is not a BinaryKnapsackBlock" ) );

 // check if the size of the variables are equal. Better not to use NItems
 // to allow different formulations.
 if( BKB->v_x.size() != v_x.size() )
  throw( std::invalid_argument( "BinaryKnapsackBlock::map_back_solution: "
                                "incompatible variables size" ) );

 // copy solution
 doubleVec xSol( v_x.size() );
 BKB->get_x( xSol.begin() );
 set_x( xSol.begin() );
 
 }  // end( BinaryKnapsackBlock::map_back_solution )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::map_forward_solution( Block * R3B , 
                                                Configuration * r3bc , 
                                                Configuration * solc )
{
 // fantastically dirty trick
 BinaryKnapsackBlock * BKB = dynamic_cast< BinaryKnapsackBlock * >( R3B );
 if( ! BKB )
  throw( std::invalid_argument( "BinaryKnapsackBlock::map_forward_solution: "
                                "R3B is not a BinaryKnapsackBlock" ) );

 BKB->map_back_solution( this , r3bc , solc );
 }

/*--------------------------------------------------------------------------*/
/*----------------------- Methods for handling Solution --------------------*/
/*--------------------------------------------------------------------------*/

Solution * BinaryKnapsackBlock::get_Solution( Configuration * solc , 
                                              bool emptys )
{
 auto * sol = new BinaryKnapsackSolution(); 

 sol->v_x.resize( v_x.size() );

 if( ! emptys )
  sol->read( this );

 return( sol ); 
 }

/*--------------------------------------------------------------------------*/

double BinaryKnapsackBlock::get_x( Index i ) const
{
 if( i >= v_x.size() )
  throw( std::invalid_argument( "BinaryKnapsackBlock::get_x: invalid item"
        ) );
 return( v_x[ i ].get_value());
 }

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::get_x( dblVec_it xSol , Range rng ) const
{
 rng.second = std::min( rng.second , Index( v_x.size() ) );

 for( Index i = rng.first ; i < rng.second ; ++i )
  *(xSol++) = v_x[ i ].get_value();
 }

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::get_x( dblVec_it xSol , c_Subset & nms ) const
{ 
 for( auto i : nms ) {
  if( i >= v_x.size() )
   throw( std::invalid_argument( "BinaryKnapsackBlock::get_x: invalid item"
         ) );
  *(xSol++) = v_x[ i ].get_value();
  }
 }

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::set_x( Index i , double value )
{
 if( i >= v_x.size() )
  throw( std::invalid_argument( "BinaryKnapsackBlock::set_x: invalid item"
        ) );
 v_x[ i ].set_value( value ); 
 }

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::set_x( c_dblVec_it xSol , Range rng )
{ 
 rng.second = std::min( rng.second , get_NItems() );

 for( Index i = rng.first ; i < rng.second ; i++ )
  v_x[ i ].set_value( *(xSol++) );
 }

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::set_x( c_dblVec_it xSol , c_Subset & nms )
{ 
 for( auto i : nms ) {
  if( i >= v_x.size() )
   throw( std::invalid_argument( "BinaryKnapsackBlock::set_x: invalid item"
         ) );
  v_x[ i ].set_value( *(xSol++) );
  }
 }

/*--------------------------------------------------------------------------*/

 bool BinaryKnapsackBlock::get_fixing_penalties(
	 std::vector< std::tuple< ColVariable * , double , double > > & pen )
{
 if( ( ! ( AR & HasVar ) ) || countCont )
  return( false );

 const Index n = v_P.size();
 const auto integer = []( double v ) {
  return( std::abs( v - std::round( v ) ) <= 1e-9 * std::max( 1.0 ,
							   std::abs( v ) ) );
  };

 // the free items, each as a maximization item of nonnegative weight: one
 // of negative weight is complemented (y = 1 - x), and the fixed ones go in
 // the capacity
 const double sgn = f_sense ? 1 : -1;  // the profits of a maximization
 double cap = f_C;
 std::vector< Index > item;
 std::vector< long > w;
 std::vector< double > p;
 std::vector< char > cmp;
 for( Index i = 0 ; i < n ; ++i ) {
  int fx = v_fxd[ i ];  // 0 free, 1 at 0, 2 at 1
  if( ( ! fx ) && v_x[ i ].is_fixed() )
   fx = v_x[ i ].get_value() > 0.5 ? 2 : 1;
  if( fx ) {
   if( fx == 2 )
    cap -= v_W[ i ];
   continue;
   }
  if( ! integer( v_W[ i ] ) )
   return( false );
  const bool neg = v_W[ i ] < 0;
  if( neg )
   cap -= v_W[ i ];  // the item at 1 to start with
  item.push_back( i );
  w.push_back( std::lround( std::abs( v_W[ i ] ) ) );
  p.push_back( neg ? - sgn * v_P[ i ] : sgn * v_P[ i ] );
  cmp.push_back( neg );
  }

 if( ( ! integer( cap ) ) || ( cap < 0 ) )
  return( false );
 const long C = std::lround( cap );
 const Index m = item.size();
 if( double( m + 1 ) * double( C + 1 ) > 1e8 )
  return( false );

 // F[ t ][ c ]: the best profit of the first t items within c, B[ t ][ c ]
 // that of the items from t on
 std::vector< std::vector< double > > F( m + 1 ,
					   std::vector< double >( C + 1 , 0 ) );
 auto B = F;
 for( Index t = 0 ; t < m ; ++t ) {
  F[ t + 1 ] = F[ t ];
  for( long c = w[ t ] ; c <= C ; ++c )
   F[ t + 1 ][ c ] = std::max( F[ t ][ c ] , F[ t ][ c - w[ t ] ] + p[ t ] );
  }
 for( Index t = m ; t-- > 0 ; ) {
  B[ t ] = B[ t + 1 ];
  for( long c = w[ t ] ; c <= C ; ++c )
   B[ t ][ c ] = std::max( B[ t + 1 ][ c ] ,
			   B[ t + 1 ][ c - w[ t ] ] + p[ t ] );
  }
 const double opt = F[ m ][ C ];

 // the best with item t out and with item t in, by the two halves
 const auto best = [ & ]( Index t , long R ) {
  double v = - Inf< double >();
  for( long c = 0 ; c <= R ; ++c )
   v = std::max( v , F[ t ][ c ] + B[ t + 1 ][ R - c ] );
  return( v );
  };

 pen.reserve( pen.size() + m );
 for( Index t = 0 ; t < m ; ++t ) {
  const double out = opt - best( t , C );
  const double in = w[ t ] <= C ? opt - ( p[ t ] + best( t , C - w[ t ] ) )
                                : Inf< double >();
  // an item complemented is at 1 when y is out
  const double p0 = cmp[ t ] ? in : out;
  const double p1 = cmp[ t ] ? out : in;
  pen.emplace_back( & v_x[ item[ t ] ] , std::max( 0.0 , p0 ) ,
		    std::max( 0.0 , p1 ) );
  }
 return( true );

 }  // end( BinaryKnapsackBlock::get_fixing_penalties )

/*--------------------------------------------------------------------------*/

bool BinaryKnapsackBlock::is_fixed( Index i ) const { 
  
  if( i >= v_fxd.size() )
    throw( std::invalid_argument( "BinaryKnapsackBlock::is_fixed: "
                                  "invalid index of the item" ) );
  
  if( v_fxd[ i ] == 0 )
   return( false );

  return( true );
 }


/*--------------------------------------------------------------------------*/
/*-------------------- Methods for handling Modification -------------------*/
/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::add_Modification( sp_Mod mod , ChnlName chnl )
{
 // every abstract Modification is translated into the data, whatever its
 // concerns_Block(): a LagBFunction moving the Lagrangian costs into the
 // Objective issues them with concerns_Block() == false, and the Solver of
 // this Block still have to see the new profits; the Modification that the
 // physical methods issue themselves come back here too, and find the data
 // already changed [see fix_x()]
 guts_of_add_Modification( mod.get() , chnl );

 mod->concerns_Block( false );
 Block::add_Modification( mod , chnl );
 }

/*--------------------------------------------------------------------------*/
/*------ METHODS FOR LOADING, PRINTING & SAVING THE BinaryKnapsackBlock ----*/
/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::print( std::ostream & output , char vlvl ) const
{ 
 output << "BinaryKnapsackBlock" << std::endl;
 output << "Number of items: " << get_NItems() << std::endl; 
 output << "Capacity: " << f_C << std::endl;
 output << "Sense of the objective: ";
 if( f_sense )
  output << "Max" << std::endl;
 else
  output << "Min" << std::endl;

 if( vlvl != 'C' )
  return;

 output << "\tWeights\tProfits\tBinary\tFixed\tFixed to\n";
 for( Index i = 0 ; i < get_NItems() ; ++i ) {
  output << "Item " << i << "\t" << v_W[ i ] << "\t" << v_P[ i ] << "\t";
  output << v_I[ i ] << "\t";
  if( v_fxd[ i ] == 0 )
   output << "0" << "\t" << "-" << std::endl;
  else {
   if( v_fxd[ i ] == 1 )
    output << "1" << "\t" << "0" << std::endl;
   else
    output << "1" << "\t" << "1" << std::endl;  
  } 
 }

 } // end( BinaryKnapsackBlock::print )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::serialize( netCDF::NcGroup & group ) const
{ 
 // call the method of Block
 Block::serialize( group );

 // BinaryKnapsackBlock data 
 netCDF::NcDim ni = group.addDim( "NItems" , get_NItems() );
 
 group.addDim( "Capacity" , get_Capacity() );
 
 ( group.addVar( "Weights" , netCDF::NcDouble() , ni ) ).putVar( v_W.data() );
 
 ( group.addVar( "Profits" , netCDF::NcDouble() , ni ) ).putVar( v_P.data() );

 // the sense is written only when it is minimization, so that a file of a
 // maximization problem is exactly what it used to be
 if( ! f_sense )
  group.putAtt( "Sense" , netCDF::NcInt() , 0 );

 if( countCont ) {
   std::vector< int > tempI( v_I.size() );
   for( Index i = 0 ; i < v_I.size() ; ++i )
    tempI[ i ] = ( int ) v_I[ i ];

   ( group.addVar( "Integrality" ,
       netCDF::NcInt(), ni ) ).putVar( tempI.data() );
  }
 }  // end( BinaryKnapsackBlock::serialize )

/*--------------------------------------------------------------------------*/
/*------------- METHODS FOR ADDING / REMOVING / CHANGING DATA --------------*/
/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::fix_x( bool value , Index i , 
                                 ModParam issueMod , ModParam issueAMod )
{
 if( i >= v_x.size() )
  throw( std::invalid_argument( "BinaryKnapsackBlock::fix_x: invalid item"
        ) );

 // check if it is already fixed
 if( ( v_x[ i ].is_fixed() ) && ( v_fxd[ i ] != 0 ) )  
  return;                                               

 // reset conditional bounds
 f_cond_lower = -Inf< double >();
 f_cond_upper = Inf< double >();

 if( not_dry_run( issueAMod ) ) {
  // the state goes first, so that the abstract Modification, which comes
  // back here [see add_Modification()], finds the item already fixed
  v_fxd[ i ] = value ? 2 : 1;
  v_x[ i ].set_value( value );
  v_x[ i ].is_fixed( true , un_ModBlock( issueAMod ) );
  }
 else
  if( not_dry_run( issueMod ) )
   v_fxd[ i ] = value ? 2 : 1;
 
 // issue physical Modification
 if( issue_pmod( issueMod , BinaryKnapsackBlockMod::changes_of(
                 BinaryKnapsackBlockMod::eFixX ) ) )
  Block::add_Modification( std::make_shared< BinaryKnapsackBlockRngdMod >(
  this , BinaryKnapsackBlockMod::eFixX , std::make_pair( i , i + 1 ) ) , 
         Observer::par2chnl( issueMod ) );

 } // end( BinaryKnapsackBlock::fix_x )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::fix_x( c_boolVec_it value , Range rng , 
                                 ModParam issueMod, ModParam issueAMod )
{
 rng.second = std::min( rng.second , Index( v_x.size() ) );
 if( rng.second <= rng.first )  // nothing to do
  return;

 Index i = rng.first;
 for(  ; i < rng.second ; ++i )
  if( ( ! v_x[ i ].is_fixed() ) && ( v_fxd[ i ] == 0 ) )
   break;      

 if( i == rng.second )  // all fixed already
  return;

 // reset conditional bounds
 f_cond_lower = -Inf< double >();
 f_cond_upper = Inf< double >();

 // one item fixed is one abstract Modification: they all go into a single
 // GroupModification, so that a Solver able to write a whole set of them in
 // one operation does that instead of one call per item
 auto nAM = un_ModBlock( make_par( par2mod( issueAMod ) ,
                                   open_channel( par2chnl( issueAMod ) ) ) );

 for( i = rng.first ; i < rng.second ; i++ ) {
  double val = *(value++); // new value

  if( ( ! v_x[ i ].is_fixed() ) && ( v_fxd[ i ] == 0 ) ) {
    if( not_dry_run( issueAMod ) ) {
     v_fxd[ i ] = val ? 2 : 1;      // the state goes first [see fix_x()]
     v_x[ i ].set_value( val );
     v_x[ i ].is_fixed( true , nAM );
    }
    else
     if( not_dry_run( issueMod ) )
      v_fxd[ i ] = val ? 2 : 1; 
  }
 }

 close_channel( par2chnl( nAM ) );

 // issue physical Modification
 if( issue_pmod( issueMod , BinaryKnapsackBlockMod::changes_of(
                 BinaryKnapsackBlockMod::eFixX ) ) )
  Block::add_Modification( std::make_shared< BinaryKnapsackBlockRngdMod >(
                           this , BinaryKnapsackBlockMod::eFixX , rng ) , 
                           Observer::par2chnl( issueMod ) );

 }  // end( BinaryKnapsackBlock::fix_x )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::fix_x( c_boolVec_it value ,Subset && nms , 
                                 bool ordered , ModParam issueMod , 
                                 ModParam issueAMod )
{
 if( nms.empty() )
  return;

 // the values follow their items when these are sorted
 boolVec sorted_value;
 if( ! ordered ) {
  std::vector< std::pair< Index , bool > > nv( nms.size() );
  for( Index h = 0 ; h < nms.size() ; ++h )
   nv[ h ] = { nms[ h ] , *(value++) };
  std::sort( nv.begin() , nv.end() , []( auto & a , auto & b ) {
   return( a.first < b.first ); } );
  sorted_value.resize( nv.size() );
  for( Index h = 0 ; h < nv.size() ; ++h ) {
   nms[ h ] = nv[ h ].first;
   sorted_value[ h ] = nv[ h ].second;
   }
  value = sorted_value.begin();
  }

 if( nms.back() >= v_x.size() )
  throw( std::invalid_argument( "BinaryKnapsackBlock::fix_x: invalid item"
        ) );
 bool done = true;
 for( auto i : nms )
  if( ( ! v_x[ i ].is_fixed() ) && ( v_fxd[ i ] == 0 ) ) {
   done = false;
   break;      
   }

 if( done )  // all fixed already
  return;

 // reset conditional bounds
 f_cond_lower = -Inf< double >();
 f_cond_upper = Inf< double >();

 // see the range version above for why they travel in one group
 auto nAM = un_ModBlock( make_par( par2mod( issueAMod ) ,
                                   open_channel( par2chnl( issueAMod ) ) ) );

 for( auto i : nms ) {
  double val = *(value++); // new value

  if( ( ! v_x[ i ].is_fixed() ) && ( v_fxd[ i ] == 0 ) ) {
    if( not_dry_run( issueAMod ) ) {
     v_fxd[ i ] = val ? 2 : 1;      // the state goes first [see fix_x()]
     v_x[ i ].set_value( val );
     v_x[ i ].is_fixed( true , nAM );
    }
    else
     if( not_dry_run( issueMod ) )
      v_fxd[ i ] = val ? 2 : 1; 
   }
  }

 close_channel( par2chnl( nAM ) );

 // issue physical Modification
 if( issue_pmod( issueMod , BinaryKnapsackBlockMod::changes_of(
                 BinaryKnapsackBlockMod::eFixX ) ) )
  Block::add_Modification( std::make_shared< BinaryKnapsackBlockSbstMod >(
                           this , BinaryKnapsackBlockMod::eFixX , 
                           std::move( nms ) ) , 
                           Observer::par2chnl( issueMod ) );

 }  // end( BinaryKnapsackBlock::fix_x )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::unfix_x( Index i , ModParam issueMod ,
                                   ModParam issueAMod )
{
 if( i >= v_x.size() )
  throw( std::invalid_argument( "BinaryKnapsackBlock::unfix_x: invalid item"
        ) );

 if( ( ! v_x[ i ].is_fixed() ) && ( v_fxd[ i ] == 0 ) )   // already unfixed
  return;                                                 // nothing to do

 // reset conditional bounds
 f_cond_lower = -Inf< double >();
 f_cond_upper = Inf< double >();
 
 if( not_dry_run( issueAMod ) ) {
  // the state goes first [see fix_x()]
  v_fxd[ i ] = 0;
  v_x[ i ].is_fixed( false , un_ModBlock( issueAMod ) );
  }
 else
  if( not_dry_run( issueMod ) )
   v_fxd[ i ] = 0; 

 // issue physical Modification 
 if( issue_pmod( issueMod , BinaryKnapsackBlockMod::changes_of(
                 BinaryKnapsackBlockMod::eUnfixX ) ) )
  Block::add_Modification( std::make_shared< BinaryKnapsackBlockRngdMod >(
     this , BinaryKnapsackBlockMod::eUnfixX , std::make_pair( i , i + 1 ) ) , 
     Observer::par2chnl( issueMod ) );

 }  // end( BinaryKnapsackBlock::unfix_x )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::unfix_x( Range rng , ModParam issueMod ,
                                   ModParam issueAMod )
{
 rng.second = std::min( rng.second , Index( v_x.size() ) );
 if( rng.second <= rng.first )  // nothing to do
  return;

 Index i = rng.first;
 for(  ; i < rng.second ; ++i )
  if( v_x[ i ].is_fixed() && ( v_fxd[ i ] != 0 ) )
   break;      

 if( i == rng.second )  // all unfixed already
  return;

 // reset conditional bounds
 f_cond_lower = -Inf< double >();
 f_cond_upper = Inf< double >();

 // see fix_x() for why they travel in one group
 if( not_dry_run( issueAMod ) ) {
  auto nAM = un_ModBlock( make_par( par2mod( issueAMod ) ,
                                    open_channel( par2chnl( issueAMod ) ) ) );

  for( i = rng.first ; i < rng.second ; ++i ) {
   v_fxd[ i ] = 0;                // the state goes first [see fix_x()]
   v_x[ i ].is_fixed( false , nAM );
   }

  close_channel( par2chnl( nAM ) );
  }
 else
  if( not_dry_run( issueMod ) ) {
   for( i = rng.first ; i < rng.second ; ++i )
    v_fxd[ i ] = 0;
   }

 // issue physical Modification
 if( issue_pmod( issueMod , BinaryKnapsackBlockMod::changes_of(
                 BinaryKnapsackBlockMod::eUnfixX ) ) )
  Block::add_Modification( std::make_shared< BinaryKnapsackBlockRngdMod >(
                           this , BinaryKnapsackBlockMod::eUnfixX , rng ) , 
                           Observer::par2chnl( issueMod ) );

 }  // end( BinaryKnapsackBlock::unfix_x )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::unfix_x( Subset && nms , bool ordered ,
                                   ModParam issueMod , ModParam issueAMod )
{
 if( nms.empty() )
  return;

 if( ! ordered )
  std::sort( nms.begin() , nms.end() );

 if( nms.back() >= v_x.size() )
  throw( std::invalid_argument( "BinaryKnapsackBlock::unfix_x: invalid item"
        ) );

 bool done = true;
 for( auto i : nms )
  if( v_x[ i ].is_fixed() && ( v_fxd[ i ] != 0 ) ) {
   done = false;
   break;      
   }

 if( done )  // all unfixed already
  return;

 // reset conditional bounds
 f_cond_lower = -Inf< double >();
 f_cond_upper = Inf< double >();

 // see fix_x() for why they travel in one group
 if( not_dry_run( issueAMod ) ) {
  auto nAM = un_ModBlock( make_par( par2mod( issueAMod ) ,
                                    open_channel( par2chnl( issueAMod ) ) ) );

  for( auto i : nms ) {
   v_fxd[ i ] = 0;                // the state goes first [see fix_x()]
   v_x[ i ].is_fixed( false , nAM );
   }

  close_channel( par2chnl( nAM ) );
  }
 else
  if( not_dry_run( issueMod ) ) {
   for( auto i : nms )
    v_fxd[ i ] = 0;
   } 
 
 // issue physical Modification
 if( issue_pmod( issueMod , BinaryKnapsackBlockMod::changes_of(
                 BinaryKnapsackBlockMod::eUnfixX ) ) )
  Block::add_Modification( std::make_shared< BinaryKnapsackBlockSbstMod >( 
                           this , BinaryKnapsackBlockMod::eUnfixX , 
                           std::move( nms ) ) , 
                           Observer::par2chnl( issueMod ) );

 }  // end( BinaryKnapsackBlock::unfix_x )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::chg_weight( double NWeight , Index item , 
                                      ModParam issueMod , ModParam issueAMod )
{
 af_no_change( "chg_weight" );

 if( item >= get_NItems() )
  throw( std::invalid_argument( "BinaryKnapsackBlock::chg_weight: "
                                "invalid item" ) );

 if( v_W[ item ] == NWeight )  // nothing to do
  return;

 // reset conditional bounds
 f_cond_lower = -Inf< double >();
 f_cond_upper = +Inf< double >();

 // which way it goes, read before it changes
 const auto chg = BinaryKnapsackBlockMod::changes_of(
                   BinaryKnapsackBlockMod::eChgWeight , NWeight > v_W[ item ] ,
                   NWeight < v_W[ item ] );

 // change both physical and abstract representation (if it exists)
 if( not_dry_run( issueAMod ) && ( AR & HasCns ) ) {
  LF( f_cnst.get_function() )->modify_coefficient( item , NWeight ,
               un_ModBlock( issueAMod ) );
  v_W[ item ] = NWeight;
  }
 else
  if( not_dry_run( issueMod ) ) // otherwise only physical representation
   v_W[ item ] = NWeight; 

 // issue physical Modification 
 if( issue_pmod( issueMod , chg ) )
  Block::add_Modification( std::make_shared< BinaryKnapsackBlockRngdMod >(
                           this , BinaryKnapsackBlockMod::eChgWeight ,
                           std::make_pair( item , item + 1 ) , chg ) ,
                           Observer::par2chnl( issueMod ) );

 }  // end( BinaryKnapsackBlock::chg_weight )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::chg_weights( MF_dbl_sp NWeight , 
                                       Range rng , 
                                       ModParam issueMod , 
                                       ModParam issueAMod )
{
 af_no_change( "chg_weights" );

 rng.second = std::min( rng.second , get_NItems() );
 if( rng.second <= rng.first )  // nothing to change
  return;

 if( NWeight.size() < rng.second - rng.first )
  throw( std::invalid_argument( "BinaryKnapsackBlock::chg_weights: the span "
				"is shorter than the Range" ) );

 auto NWeight_it = NWeight.begin();

 if( std::equal( NWeight_it , NWeight_it + ( rng.second - rng.first ) ,
     v_W.begin() + rng.first ) )
  return;  // nothing changes, avoid issuing the Modification

 // reset conditional bounds
 f_cond_lower = -Inf< double >();
 f_cond_upper = +Inf< double >();

 // which way they go, read before they change
 const auto chg = moved( BinaryKnapsackBlockMod::eChgWeight , v_W , rng ,
                         NWeight_it );

 // change both physical and abstract representation (if it exists)
 if( not_dry_run( issueAMod ) && ( AR & HasCns ) ) {
  // physical representation
  std::copy( NWeight_it , NWeight_it + ( rng.second - rng.first ) ,
             v_W.begin() + rng.first );

  // abstract representation
  LF( f_cnst.get_function() )->modify_coefficients(
    doubleVec( NWeight_it , NWeight_it + ( rng.second - rng.first ) ) ,
    rng , un_ModBlock( issueAMod ) );
  }
 else
  if( not_dry_run( issueMod ) )
   // otherwise change only physical representation 
   std::copy( NWeight_it , NWeight_it + ( rng.second - rng.first ) ,
        v_W.begin() + rng.first );

 // issue physical Modification 
 if( issue_pmod( issueMod , chg ) )
  Block::add_Modification( std::make_shared< BinaryKnapsackBlockRngdMod >(
        this , BinaryKnapsackBlockMod::eChgWeight , rng , chg ) ,
         Observer::par2chnl( issueMod ) );

 }  // end( BinaryKnapsackBlock::chg_weights( Range ) )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::chg_weights( MF_dbl_sp NWeight,
                                       Subset && nms , bool ordered ,  
                                       ModParam issueMod ,
                                       ModParam issueAMod )
{
 af_no_change( "chg_weights" );

 if( nms.empty() )  // nothing to change
  return;

 if( NWeight.size() < nms.size() )
  throw( std::invalid_argument( "BinaryKnapsackBlock::chg_weights: the span "
				"is shorter than the Subset" ) );

 auto NWeight_it = NWeight.begin();

 if( is_equal( v_W , nms , NWeight_it , get_NItems() ) )
  return;  // actually nothing changes, avoid issuing the Modification

 // reset conditional bounds
 f_cond_lower = -Inf< double >();
 f_cond_upper = +Inf< double >();

 // which way they go, read before they change
 const auto chg = moved( BinaryKnapsackBlockMod::eChgWeight , v_W , nms ,
                         NWeight_it );

 // change both physical and abstract representation (if it exists)
 if( not_dry_run( issueAMod ) && ( AR & HasCns ) ) {
  // physical representation
  copyidx( v_W , nms , NWeight_it );
  
  // abstract representation
  LF( f_cnst.get_function() )->modify_coefficients(
             doubleVec( NWeight_it , NWeight_it + nms.size() ) , 
             Subset( nms ) , ordered ,
             un_ModBlock( issueAMod ) );
  } 
 else
  if( not_dry_run( issueMod ) )
   // otherwise change only physical representation 
   copyidx( v_W , nms , NWeight_it );

 // issue physical Modification 
 if( issue_pmod( issueMod , chg ) ) {
  if( ! ordered )
   std::sort( nms.begin() , nms.end() );

  Block::add_Modification( std::make_shared< BinaryKnapsackBlockSbstMod >(
       this , BinaryKnapsackBlockMod::eChgWeight , std::move( nms ) , chg ) ,
         Observer::par2chnl( issueMod ) );
  }
 }  // end( BinaryKnapsackBlock::chg_weights( Subset ) )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::chg_profit( double NProfit , Index item , 
                                      ModParam issueMod , ModParam issueAMod )
{
 if( item >= get_NItems() )
  throw( std::invalid_argument(
        "BinaryKnapsackBlock::chg_profit: invalid item" ) );

 if( v_P[ item ] == NProfit )  // nothing to do
  return;

 // reset conditional bounds
 f_cond_lower = -Inf< double >();
 f_cond_upper = +Inf< double >();

 // which way it goes, read before it changes
 const auto chg = BinaryKnapsackBlockMod::changes_of(
                   BinaryKnapsackBlockMod::eChgProfit , NProfit > v_P[ item ] ,
                   NProfit < v_P[ item ] );

 // change both physical and abstract representation (if it exists)
 if( not_dry_run( issueAMod ) && ( AR & HasObj ) ) {
  // physical representation
  v_P[ item ] = NProfit; 

  // abstract representation
  LF( f_obj.get_function() )->modify_coefficient( item , NProfit ,
              un_ModBlock( issueAMod ) );
  }
 else
  if( not_dry_run( issueMod ) ) // otherwise only physical representation 
   v_P[ item ] = NProfit;

 // issue physical Modification 
 if( issue_pmod( issueMod , chg ) )
  Block::add_Modification( std::make_shared< BinaryKnapsackBlockRngdMod >(
                           this , BinaryKnapsackBlockMod::eChgProfit ,
                           std::make_pair( item , item + 1 ) , chg ) ,
                           Observer::par2chnl( issueMod ) );

 }  // end( BinaryKnapsackBlock::chg_profit )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::chg_profits( MF_dbl_sp NProfit , Range rng , 
                                       ModParam issueMod ,
                                       ModParam issueAMod )
{
 rng.second = std::min( rng.second , get_NItems() );
 if( rng.second <= rng.first )  // nothing to change
  return;

 if( NProfit.size() < rng.second - rng.first )
  throw( std::invalid_argument( "BinaryKnapsackBlock::chg_profits: the span "
				"is shorter than the Range" ) );

 auto NProfit_it = NProfit.begin();

 if( std::equal( NProfit_it , NProfit_it + ( rng.second - rng.first ) ,
             v_P.begin() + rng.first ) )
  return;  // nothing changes, avoid issuing the Modification

 // reset conditional bounds
 f_cond_lower = -Inf< double >();
 f_cond_upper = +Inf< double >();

 // which way they go, read before they change
 const auto chg = moved( BinaryKnapsackBlockMod::eChgProfit , v_P , rng ,
                         NProfit_it );

 // change both physical and abstract representation (if it exists)
 if( not_dry_run( issueAMod ) && ( AR & HasObj ) ) {
  
  // physical representation
  std::copy( NProfit_it , NProfit_it + ( rng.second - rng.first ) ,
             v_P.begin() + rng.first );
  
  // abstract representation  
  LF( f_obj.get_function() )->modify_coefficients(
    doubleVec( NProfit_it , NProfit_it + ( rng.second - rng.first ) ) ,
    rng , un_ModBlock( issueAMod ) );
  }
 else
  if( not_dry_run( issueMod ) )  // otherwise only physical representation 
   std::copy( NProfit_it , NProfit_it + ( rng.second - rng.first ) ,
        v_P.begin() + rng.first );

 // issue physical Modification 
 if( issue_pmod( issueMod , chg ) )
  Block::add_Modification( std::make_shared< BinaryKnapsackBlockRngdMod >(
          this , BinaryKnapsackBlockMod::eChgProfit , rng , chg ) ,
         Observer::par2chnl( issueMod ) );

 }  // end( BinaryKnapsackBlock::chg_profits( Range ) )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::chg_profits( MF_dbl_sp NProfit ,
                                       Subset && nms , bool ordered ,  
                                       ModParam issueMod ,
                                       ModParam issueAMod )
{
 if( nms.empty() )  // nothing to change
  return;

 if( NProfit.size() < nms.size() )
  throw( std::invalid_argument( "BinaryKnapsackBlock::chg_profits: the span "
				"is shorter than the Subset" ) );

 auto NProfit_it = NProfit.begin();

 if( is_equal( v_P , nms , NProfit_it , get_NItems() ) )
  return;  // actually nothing changes, avoid issuing the Modification

 // reset conditional bounds
 f_cond_lower = -Inf< double >();
 f_cond_upper = +Inf< double >();

 // which way they go, read before they change
 const auto chg = moved( BinaryKnapsackBlockMod::eChgProfit , v_P , nms ,
                         NProfit_it );

 // change both physical and abstract representation (if it exists)
 if( not_dry_run( issueAMod ) && ( AR & HasObj ) ) {
  // physical representation
  copyidx( v_P , nms , NProfit_it );
  
  // abstract representation
  LF( f_obj.get_function() )->modify_coefficients(
       doubleVec( NProfit_it , NProfit_it + nms.size() ) , 
       Subset( nms ) , ordered , un_ModBlock( issueAMod ) );
  } 
 else
  if( not_dry_run( issueMod ) )
   // otherwise change only physical representation 
   copyidx( v_P , nms , NProfit_it );

 // issue physical Modification 
 if( issue_pmod( issueMod , chg ) ) {
  if( ! ordered )
   std::sort( nms.begin() , nms.end() );

  Block::add_Modification( std::make_shared< BinaryKnapsackBlockSbstMod >(
        this , BinaryKnapsackBlockMod::eChgProfit , std::move( nms ) , chg ) ,
         Observer::par2chnl( issueMod ) );
  }
 }  // end( BinaryKnapsackBlock::chg_profits( Subset ) )

/*--------------------------------------------------------------------------*/ 

void BinaryKnapsackBlock::chg_integrality( bool NIntegrality , Index item , 
                                           ModParam issueMod ,
                                           ModParam issueAMod )
{
 af_no_change( "chg_integrality" );

 if( item >= get_NItems() )
  throw( std::invalid_argument(
       "BinaryKnapsackBlock::chg_integrality: invalid item" ) );
 
 if( v_I[ item ] == NIntegrality )  // nothing to do
  return;

 // change both physical and abstract representation (if it exists)
 if( not_dry_run( issueAMod ) && ( AR & HasObj ) ) {
  // physical representation
  v_I[ item ] = NIntegrality; 

  // abstract representation
  if( NIntegrality ) {
    if( v_x[ item ].get_type() == ColVariable::kPosUnitary ) {
     v_x[ item ].set_type( ColVariable::kBinary ,
         un_ModBlock( issueAMod ) );
     countCont--;
     }
   }
  else
   if( v_x[ item ].get_type() == ColVariable::kBinary ) {
    v_x[ item ].set_type( ColVariable::kPosUnitary ,
        un_ModBlock( issueAMod ) );
    countCont++;
    }
  } 
 else
  if( not_dry_run( issueMod ) )  // otherwise only physical representation 
  v_I[ item ] = NIntegrality;
 

 // issue physical Modification 
 if( issue_pmod( issueMod , BinaryKnapsackBlockMod::changes_of(
                 BinaryKnapsackBlockMod::eChgIntegrality ) ) )
  Block::add_Modification( std::make_shared< BinaryKnapsackBlockRngdMod >(
                           this , BinaryKnapsackBlockMod::eChgIntegrality ,
                           std::make_pair( item , item + 1 ) ), 
                           Observer::par2chnl( issueMod ) );

 }  // end( BinaryKnapsackBlock::chg_integrality )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::chg_integrality( c_boolVec_it NIntegrality ,
                                           Range rng , ModParam issueMod ,
                                                       ModParam issueAMod )
{
 af_no_change( "chg_integrality" );

 rng.second = std::min( rng.second , get_NItems() );

 if( rng.second <= rng.first )  // nothing to change
  return;   

 if( std::equal(  NIntegrality , NIntegrality + ( rng.second - rng.first ) ,
                  v_I.begin() + rng.first ) )
  return;  // nothing changes, avoid issuing the Modification

 // change both physical and abstract representation (if it exists)
 if( not_dry_run( issueAMod ) && ( AR & HasObj ) ) {
  // physical representation
  std::copy( NIntegrality , NIntegrality + ( rng.second - rng.first ) ,
             v_I.begin() + rng.first );
  
  // abstract representation
  for( Index i = 0 ; i < rng.second - rng.first ; ++i ) {
   if( NIntegrality[ i ] ) {
    if( v_x[ rng.first + i ].get_type() == ColVariable::kPosUnitary ) {
     v_x[ rng.first + i ].set_type( ColVariable::kBinary ,
            un_ModBlock( issueAMod ) );
     countCont--;
     }
    }
   else
    if( v_x[ rng.first + i ].get_type() == ColVariable::kBinary ) {
     v_x[ rng.first + i ].set_type( ColVariable::kPosUnitary ,
            un_ModBlock( issueAMod ) );
     countCont++;
     }
   }
  }
 else
  if( not_dry_run( issueMod ) )  // otherwise only physical representation 
  std::copy( NIntegrality , NIntegrality + ( rng.second - rng.first ) ,
             v_I.begin() + rng.first );

 // issue physical Modification 
 if( issue_pmod( issueMod , BinaryKnapsackBlockMod::changes_of(
                 BinaryKnapsackBlockMod::eChgIntegrality ) ) )
  Block::add_Modification( std::make_shared< BinaryKnapsackBlockRngdMod >(
                           this , BinaryKnapsackBlockMod::eChgIntegrality , 
                           rng ) , Observer::par2chnl( issueMod ) );

 }  // end( BinaryKnapsackBlock::chg_integrality( Range ) )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::chg_integrality( c_boolVec_it NIntegrality,
                                           Subset && nms , bool ordered , 
                                           ModParam issueMod ,
                                           ModParam issueAMod )
{
 af_no_change( "chg_integrality" );

 if( nms.empty() )  // nothing to change
  return;            

 if( is_equal( v_I , nms , NIntegrality , get_NItems() ) )
  return;  // actually nothing changes, avoid issuing the Modification

 // change both physical and abstract representation (if it exists)
 if( not_dry_run( issueAMod ) && ( AR & HasObj ) ) {
  // physical representation
  copyidx( v_I , nms , NIntegrality );
  
 // abstract representation
  for(Index i = 0 ; i < nms.size() ; i++ ) {
   if( NIntegrality[ i ] ) {
    if( v_x[ nms[ i ] ].get_type() == ColVariable::kPosUnitary ) {
     v_x[ nms[ i ] ].set_type( ColVariable::kBinary ,
             un_ModBlock( issueAMod ) );
     countCont--;
     }
    }
   else
    if( v_x[ nms[ i ] ].get_type() == ColVariable::kBinary) {
     v_x[ nms[ i ] ].set_type( ColVariable::kPosUnitary ,
             un_ModBlock( issueAMod ) );
     countCont++;
     }
   }
  } 
 else
  if( not_dry_run( issueMod ) )
   // otherwise change only physical representation 
   copyidx( v_I , nms , NIntegrality );

 // issue physical Modification 
 if( issue_pmod( issueMod , BinaryKnapsackBlockMod::changes_of(
                 BinaryKnapsackBlockMod::eChgIntegrality ) ) ) {
  if( ! ordered )
   std::sort( nms.begin() , nms.end() );

  Block::add_Modification( std::make_shared< BinaryKnapsackBlockSbstMod >(
    this, BinaryKnapsackBlockMod::eChgIntegrality , std::move( nms ) ), 
         Observer::par2chnl( issueMod ) );
  }
 }  // end( BinaryKnapsackBlock::chg_integrality( Subset ) )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::chg_capacity( double NC , ModParam issueMod ,
                      ModParam issueAMod )
{
 af_no_change( "chg_capacity" );

 if( f_C == NC )  // nothing to do
  return;

 // reset conditional bounds
 f_cond_lower = -Inf< double >();
 f_cond_upper = +Inf< double >();

 // which way it goes, read before it changes
 const auto chg = BinaryKnapsackBlockMod::changes_of(
                   BinaryKnapsackBlockMod::eChgCapacity , NC > f_C ,
                   NC < f_C );

 // change both physical and abstract representation (if it exists)
 if( not_dry_run( issueAMod ) && ( AR & HasCns ) ) {
  f_C = NC; 
  f_cnst.set_rhs( NC , un_ModBlock( issueAMod ) );
  } 
 else
  if( not_dry_run( issueMod ) )  // otherwise only physical representation 
   f_C = NC;

 // issue physical Modification
 if( issue_pmod( issueMod , chg ) )
  Block::add_Modification( std::make_shared< BinaryKnapsackBlockMod >( this ,
                           BinaryKnapsackBlockMod::eChgCapacity , chg ) ,
                           Observer::par2chnl( issueMod ) );

 }  // end( BinaryKnapsackBlock::chg_capacity )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::set_objective_sense( bool sense ,
                                               ModParam issueMod ,
                                               ModParam issueAMod )
{
 if( f_sense == sense )  // nothing to do
  return;

 // reset conditional bounds
 f_cond_lower = -Inf< double >();
 f_cond_upper = +Inf< double >();

 // change both physical and abstract representation (if it exists)
 if( not_dry_run( issueAMod ) && ( AR & HasObj ) ) {
  f_sense = sense; 
  f_obj.set_sense( sense ? Objective::eMax : Objective::eMin ,
       un_ModBlock( issueAMod ) );
  } 
 else
  if( not_dry_run( issueMod ) )  // otherwise only physical representation 
   f_sense = sense;
 
 // issue physical Modification 
 if( issue_pmod( issueMod , BinaryKnapsackBlockMod::changes_of(
                 BinaryKnapsackBlockMod::eChgSense ) ) )
  Block::add_Modification( std::make_shared< BinaryKnapsackBlockMod >( this ,
                           BinaryKnapsackBlockMod::eChgSense ) , 
                           Observer::par2chnl( issueMod ) );

 }  // end( BinaryKnapsackBlock::set_objective_sense )

/*--------------------------------------------------------------------------*/
/*-------------------------- PRIVATE METHODS -------------------------------*/
/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::guts_of_destructor( void )
{
 f_cnst.clear();  // clear the constraint
 f_obj.clear();   // clear the objective function

 // the arc-flow formulation, its rows before the Variable they have
 for( auto & c : v_af_link )
  c.clear();
 for( auto & c : l_af_flow )
  c.clear();
 v_af_link.clear();
 l_af_flow.clear();
 l_af_arc.clear();
 m_af_flow.clear();
 s_af_arc.clear();
 m_af_var.clear();
 s_af_sol.clear();
 v_af_w.clear();
 f_form = 0;
 reset_dynamic_constraints();
 reset_dynamic_variables();

 v_x.clear();     // clear all variables

 // reset conditional bounds
 f_cond_lower = -Inf< double >();
 f_cond_upper = +Inf< double >();

 // explicitly reset Constraint and Variables
 reset_static_constraints();
 reset_static_variables();
 reset_objective();

 AR = 0;
 }

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::af_generate( void )
{
 const Index n = get_NItems();
 if( countCont )
  throw( std::invalid_argument( "BinaryKnapsackBlock::generate_abstract_"
                                "constraints: the arc-flow formulation "
                                "needs every item to be binary" ) );

 // the integer weights of the complemented items, and their capacity
 v_af_w.resize( n );
 f_af_cap = long( std::floor( f_C ) );
 for( Index i = 0 ; i < n ; ++i ) {
  const double w = std::round( v_W[ i ] );
  if( std::abs( w - v_W[ i ] ) > 1e-9 * std::max( 1.0 , std::abs( w ) ) )
   throw( std::invalid_argument( "BinaryKnapsackBlock::generate_abstract_"
                                 "constraints: the arc-flow formulation "
                                 "needs integer weights" ) );
  v_af_w[ i ] = long( std::abs( w ) );
  if( w < 0 )
   f_af_cap += v_af_w[ i ];
  }

 // the rows X[ i ] - ( the flow on the arcs setting X[ i ] = 1 ) = 0: their
 // LinearFunction are made by af_add_arcs() with all the arcs they have,
 // since a ColVariable is active in a FRowConstraint only if it is in its
 // LinearFunction when this is set, or if a Modification adds it
 v_af_link.resize( n );
 for( auto & c : v_af_link )
  c.set_both( 0 , eNoMod );

 add_dynamic_variable( l_af_arc , "BKB_arc" );
 add_dynamic_constraint( l_af_flow , "BKB_flow" );

 if( f_form == 1 ) {
  af_add_source( eNoMod );
  af_add_arcs( af_all_arcs() , eNoMod );
  }
 else
  if( f_form == 2 )
   af_start( eNoMod );

 // the rows that no arc has reached; with 3, all of them, and those
 // linking the X to the arcs are relaxed until the formulation starts
 if( ( ! l_af_flow.empty() ) && ( ! l_af_flow.front().get_function() ) )
  l_af_flow.front().set_function( new LinearFunction() , eNoMod );
 for( Index i = 0 ; i < n ; ++i )
  if( ! v_af_link[ i ].get_function() )
   v_af_link[ i ].set_function( new LinearFunction(
                   LinearFunction::v_coeff_pair{ { & v_x[ i ] , 1 } } , 0 ) ,
                                eNoMod );
 if( f_form == 3 )
  for( auto & c : v_af_link )
   c.relax( true , eNoMod );

 add_static_constraint( v_af_link , "BKB_link" );

 }  // end( BinaryKnapsackBlock::af_generate )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::af_add_source( ModParam issueMod )
{
 // the row of the source ( 0 , 0 ), sending the unit of flow: without
 // Modification its LinearFunction is made by af_add_arcs() with all the
 // arcs out of it [see af_generate()], with them it is an empty one that
 // the Modification adding the arcs then reach
 std::list< FRowConstraint > src( 1 );
 src.front().set_both( 1 , eNoMod );
 if( issueMod != eNoMod )
  src.front().set_function( new LinearFunction() , eNoMod );
 m_af_flow[ 0 ] = & src.front();
 add_dynamic_constraints( l_af_flow , src , issueMod );

 }  // end( BinaryKnapsackBlock::af_add_source )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::af_start( ModParam issueMod )
{
 const Index n = get_NItems();
 af_add_source( issueMod );

 // the solution using the least weight
 std::vector< bool > x( n );
 for( Index i = 0 ; i < n ; ++i )
  x[ i ] = ( v_fxd[ i ] == 2 ) || ( ( ! v_fxd[ i ] ) && ( v_W[ i ] < 0 ) );
 // and the one with only the items fixed to 1, the empty one if none is,
 // when it fits: a solution that the constraints linking the Block to
 // others (e.g., "at most one of these") allow more often than the former
 std::vector< bool > x0( n );
 double w0 = 0;
 for( Index i = 0 ; i < n ; ++i )
  if( ( x0[ i ] = ( v_fxd[ i ] == 2 ) ) )
   w0 += v_W[ i ];
 if( ( x0 != x ) && ( w0 <= f_C ) )
  af_add_paths( { x , x0 } , issueMod );
 else
  af_add_paths( { x } , issueMod );

 }  // end( BinaryKnapsackBlock::af_start )

/*--------------------------------------------------------------------------*/

std::vector< BinaryKnapsackBlock::af_node >
BinaryKnapsackBlock::af_all_arcs( void ) const
{
 const Index n = get_NItems();

 // all the arcs reachable from ( 0 , 0 ), layer by layer
 std::vector< af_node > arcs;
 if( f_af_cap < 0 )
  return( arcs );
 const af_node w = af_node( f_af_cap ) + 1;
 std::vector< bool > reach( w , false );
 reach[ 0 ] = true;
 for( Index i = 0 ; i < n ; ++i ) {
  std::vector< bool > next( reach.size() , false );
  for( af_node st = 0 ; st < reach.size() ; ++st ) {
   if( ! reach[ st ] )
    continue;
   for( int val = 0 ; val < 2 ; ++val ) {
    if( ( v_fxd[ i ] == 1 && val ) || ( v_fxd[ i ] == 2 && ( ! val ) ) )
     continue;
    const long c = ( v_W[ i ] >= 0 ) == bool( val ) ? v_af_w[ i ] : 0;
    if( long( st ) + c > f_af_cap )
     continue;
    next[ st + c ] = true;
    arcs.push_back( 2 * ( i * w + st ) + val );
    }
   }
  reach = std::move( next );
  }

 return( arcs );

 }  // end( BinaryKnapsackBlock::af_all_arcs )

/*--------------------------------------------------------------------------*/

std::vector< std::vector< bool > >
BinaryKnapsackBlock::af_penalty_paths( double frac , double eps ,
                                       double cap , bool late ) const
{
 std::vector< std::vector< bool > > paths;
 const Index n = get_NItems();
 if( f_af_cap < 0 )
  return( paths );
 const Index w = Index( f_af_cap ) + 1;
 const double s = f_sense ? 1 : -1;  // the best is the largest s * value
 const double ninf = - Inf< double >();
 const auto lf = static_cast< const LinearFunction * >( f_obj.get_function() );

 // the profit of X[ i ] = val, and the weight it takes in the arc-flow graph
 std::vector< double > p( n );
 for( Index i = 0 ; i < n ; ++i )
  p[ i ] = s * lf->get_coefficient( i );
 auto cost = [ & ]( Index i , int val ) -> Index {
  return( ( v_W[ i ] >= 0 ) == bool( val ) ? Index( v_af_w[ i ] ) : 0 );
  };
 auto allowed = [ & ]( Index i , int val ) {
  return( ! ( ( v_fxd[ i ] == 1 && val ) || ( v_fxd[ i ] == 2 && ! val ) ) );
  };
 auto same = [ ]( double a , double b ) {
  return( std::abs( a - b ) <= 1e-9 * std::max( 1.0 , std::abs( a ) ) );
  };

 // F[ i ][ st ] the best from the source to the node ( i , st ), B[ i ][ st ]
 // the best from it to a sink
 std::vector< std::vector< double > > F( n + 1 ,
                                         std::vector< double >( w , ninf ) );
 std::vector< std::vector< double > > B( n + 1 ,
                                         std::vector< double >( w , ninf ) );
 F[ 0 ][ 0 ] = 0;
 for( Index i = 0 ; i < n ; ++i )
  for( Index st = 0 ; st < w ; ++st )
   if( F[ i ][ st ] > ninf )
    for( int val = 0 ; val < 2 ; ++val )
     if( allowed( i , val ) && ( st + cost( i , val ) < w ) ) {
      auto & f = F[ i + 1 ][ st + cost( i , val ) ];
      f = std::max( f , F[ i ][ st ] + p[ i ] * val );
      }
 std::fill( B[ n ].begin() , B[ n ].end() , 0 );
 for( Index i = n ; i-- > 0 ; )
  for( Index st = 0 ; st < w ; ++st )
   for( int val = 0 ; val < 2 ; ++val )
    if( allowed( i , val ) && ( st + cost( i , val ) < w ) &&
        ( B[ i + 1 ][ st + cost( i , val ) ] > ninf ) )
     B[ i ][ st ] = std::max( B[ i ][ st ] ,
                              p[ i ] * val + B[ i + 1 ][ st + cost( i , val ) ] );
 const double best = B[ 0 ][ 0 ];
 if( best == ninf )
  return( paths );

 // the solution through the node ( i , st ) with X[ i ] = val, back to the
 // source along F and on to a sink along B
 auto solution = [ & ]( Index i , Index st , int val ) {
  std::vector< bool > x( n );
  x[ i ] = val;
  for( Index k = i , t = st ; k-- > 0 ; )
   for( int v = 0 ; v < 2 ; ++v ) {
    const Index c = cost( k , v );
    if( allowed( k , v ) && ( t >= c ) && ( F[ k ][ t - c ] > ninf ) &&
        same( F[ k ][ t - c ] + p[ k ] * v , F[ k + 1 ][ t ] ) ) {
     x[ k ] = v;
     t -= c;
     break;
     }
    }
  for( Index k = i + 1 , t = st + cost( i , val ) ; k < n ; ++k )
   for( int v = 0 ; v < 2 ; ++v ) {
    const Index c = cost( k , v );
    if( allowed( k , v ) && ( t + c < w ) && ( B[ k + 1 ][ t + c ] > ninf ) &&
        same( p[ k ] * v + B[ k + 1 ][ t + c ] , B[ k ][ t ] ) ) {
     x[ k ] = v;
     t += c;
     break;
     }
    }
  return( x );
  };

 // the best solution, and for each unfixed item the best one with it at
 // the value it does not have there, whose penalty is how much worse it is
 std::vector< bool > xb = solution( 0 , 0 , 0 );
 for( int v = 0 ; v < 2 ; ++v )
  if( allowed( 0 , v ) && ( cost( 0 , v ) < w ) &&
      ( B[ 1 ][ cost( 0 , v ) ] > ninf ) &&
      same( p[ 0 ] * v + B[ 1 ][ cost( 0 , v ) ] , best ) ) {
   xb = solution( 0 , 0 , v );
   break;
   }
 paths.push_back( xb );

 std::vector< std::tuple< double , Index , Index > > pen;
 Index unfixed = 0;
 for( Index i = 0 ; i < n ; ++i ) {
  if( v_fxd[ i ] )
   continue;
  ++unfixed;
  const int val = ! xb[ i ];
  double bv = ninf;
  Index bst = 0;
  for( Index st = 0 ; st + cost( i , val ) < w ; ++st )
   if( ( F[ i ][ st ] > ninf ) && ( B[ i + 1 ][ st + cost( i , val ) ] > ninf ) )
    if( const double v = F[ i ][ st ] + p[ i ] * val +
                         B[ i + 1 ][ st + cost( i , val ) ] ; v > bv ) {
     bv = v;
     bst = st;
     }
  if( bv > ninf )
   pen.emplace_back( best - bv , i , bst );
  }

 std::sort( pen.begin() , pen.end() );
 const Index k = std::min( Index( pen.size() ) ,
                           Index( std::ceil( frac * unfixed ) ) );
 for( Index h = 0 ; h < k ; ++h ) {
  const auto [ q , i , st ] = pen[ h ];
  paths.push_back( solution( i , st , ! xb[ i ] ) );
  }

 if( eps < 0 )
  return( paths );

 // the arcs, as 2 * ( i * w + st ) + val, on the paths added so far
 std::unordered_set< af_node > on_path;
 bool fresh = false;  // whether one of them is not in the formulation
 auto mark = [ & ]( const std::vector< bool > & x ) {
  for( Index k = 0 , t = 0 ; k < n ; t += cost( k , x[ k ] ) , ++k ) {
   const af_node a = 2 * ( af_node( k ) * w + t ) + x[ k ];
   on_path.insert( a );
   fresh = fresh || ( ! s_af_arc.count( a ) );
   }
  };
 for( const auto & x : paths )
  mark( x );

 if( late && fresh )
  return( paths );

 // the arcs of reduced cost <= eps that are neither in the formulation nor
 // on one of those paths, by increasing reduced cost
 std::vector< std::tuple< double , Index , Index , int > > arcs;
 for( Index i = 0 ; i < n ; ++i )
  for( Index st = 0 ; st < w ; ++st ) {
   if( F[ i ][ st ] == ninf )
    continue;
   for( int val = 0 ; val < 2 ; ++val ) {
    if( ( ! allowed( i , val ) ) || ( st + cost( i , val ) >= w ) ||
        ( B[ i + 1 ][ st + cost( i , val ) ] == ninf ) )
     continue;
    const double rc = best - ( F[ i ][ st ] + p[ i ] * val +
                               B[ i + 1 ][ st + cost( i , val ) ] );
    if( rc > eps )
     continue;
    const af_node a = 2 * ( af_node( i ) * w + st ) + val;
    if( ! s_af_arc.count( a ) )
     arcs.emplace_back( rc , i , st , val );
    }
   }
 std::sort( arcs.begin() , arcs.end() );

 // the best path through each of them not on a path added before, at
 // most ceil( cap * unfixed ) of them if cap > 0
 const std::size_t most = cap > 0 ?
  std::size_t( std::ceil( cap * unfixed ) ) : arcs.size();
 std::size_t added = 0;
 for( const auto & [ rc , i , st , val ] : arcs ) {
  if( added >= most )
   break;
  if( on_path.count( 2 * ( af_node( i ) * w + st ) + val ) )
   continue;
  paths.push_back( solution( i , st , val ) );
  mark( paths.back() );
  ++added;
  }

 return( paths );

 }  // end( BinaryKnapsackBlock::af_penalty_paths )

/*--------------------------------------------------------------------------*/

std::vector< std::vector< bool > >
BinaryKnapsackBlock::af_flow_paths( void ) const
{
 // the paths into which the current value of the arc Variable decomposes,
 // each taking the largest flow at every node and as much flow as the
 // least of its arcs, which this leaves empty
 std::vector< std::vector< bool > > paths;
 const Index n = get_NItems();
 if( f_af_cap < 0 )
  return( paths );
 const af_node w = af_node( f_af_cap ) + 1;
 constexpr double eps = 1e-6;

 std::unordered_map< af_node , double > res;
 for( const auto & [ k , v ] : m_af_var )
  if( v->get_value() > eps )
   res[ k ] = v->get_value();

 std::vector< af_node > path( n );
 for( ; ; ) {
  std::vector< bool > x( n );
  double flow = Inf< double >();
  af_node st = 0;
  for( Index i = 0 ; i < n ; ++i ) {
   auto best = res.end();
   for( int val = 0 ; val < 2 ; ++val ) {
    const auto it = res.find( 2 * ( i * w + st ) + val );
    if( ( it != res.end() ) && ( it->second > eps ) &&
	( ( best == res.end() ) || ( it->second > best->second ) ) )
     best = it;
    }
   if( best == res.end() )
    return( paths );  // no flow left (but for the tolerance)
   path[ i ] = best->first;
   flow = std::min( flow , best->second );
   x[ i ] = best->first & 1;
   if( ( v_W[ i ] >= 0 ) == x[ i ] )
    st += v_af_w[ i ];
   }
  for( auto k : path )
   res[ k ] -= flow;
  paths.push_back( std::move( x ) );
  }

 }  // end( BinaryKnapsackBlock::af_flow_paths )

/*--------------------------------------------------------------------------*/

bool BinaryKnapsackBlock::af_path( const std::vector< bool > & x ,
                                   std::vector< af_node > & path ) const
{
 // the arcs of the path of x, each as 2 * its tail + the value of X[ i ],
 // as long as x respects the fixings and fits
 path.clear();
 if( f_af_cap < 0 )
  return( false );
 const af_node w = af_node( f_af_cap ) + 1;
 long st = 0;
 for( Index i = 0 ; i < get_NItems() ; ++i ) {
  const int val = x[ i ];
  if( ( v_fxd[ i ] == 1 && val ) || ( v_fxd[ i ] == 2 && ( ! val ) ) )
   return( false );
  path.push_back( 2 * ( i * w + af_node( st ) ) + val );
  st += ( v_W[ i ] >= 0 ) == bool( val ) ? v_af_w[ i ] : 0;
  if( st > f_af_cap )
   return( false );
  }
 return( true );

 }  // end( BinaryKnapsackBlock::af_path )

/*--------------------------------------------------------------------------*/

bool BinaryKnapsackBlock::af_add_paths(
                         const std::vector< std::vector< bool > > & paths ,
                         ModParam issueMod )
{
 // the paths of the solutions, those that are not being skipped
 std::vector< af_node > arcs;
 std::vector< af_node > path;
 bool all = true;
 for( const auto & x : paths )
  if( af_path( x , path ) ) {
   arcs.insert( arcs.end() , path.begin() , path.end() );
   s_af_sol.insert( x );
   }
  else
   all = false;

 std::sort( arcs.begin() , arcs.end() );
 arcs.erase( std::unique( arcs.begin() , arcs.end() ) , arcs.end() );
 af_add_arcs( arcs , issueMod );
 return( all );

 }  // end( BinaryKnapsackBlock::af_add_paths )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::af_add_arcs( const std::vector< af_node > & arcs ,
                                       ModParam issueMod )
{
 // arcs are sorted, hence by layer, so the tail of each is either in the
 // formulation or the head of an arc before it
 const Index n = get_NItems();
 const af_node w = af_node( f_af_cap ) + 1;

 // the rows are visited in the order they are first met, not in that of
 // their addresses, so that the Modification are the same in every run
 std::list< ColVariable > newarcs;
 std::unordered_map< FRowConstraint * , LinearFunction::v_coeff_pair > add;
 std::vector< FRowConstraint * > addorder;
 std::unordered_map< af_node , LinearFunction::v_coeff_pair > newrows;
 std::vector< af_node > neworder;

 auto addto = [ & ]( FRowConstraint * row , ColVariable * a , double c ) {
  auto [ it , fresh ] = add.try_emplace( row );
  if( fresh )
   addorder.push_back( row );
  it->second.emplace_back( a , c );
  };

 // the coefficient c of arc a in the flow row of node v
 auto put = [ & ]( af_node v , ColVariable * a , double c ) {
  if( auto it = m_af_flow.find( v ) ; it != m_af_flow.end() )
   addto( it->second , a , c );
  else {
   auto [ nit , fresh ] = newrows.try_emplace( v );
   if( fresh )
    neworder.push_back( v );
   nit->second.emplace_back( a , c );
   }
  };

 for( auto key : arcs ) {
  if( ! s_af_arc.insert( key ).second )
   continue;  // in the formulation already
  const int val = key % 2;
  const af_node tail = key / 2;
  const Index i = tail / w;
  const af_node st = tail % w;
  const long c = ( v_W[ i ] >= 0 ) == bool( val ) ? v_af_w[ i ] : 0;
  const af_node head = ( i + 1 ) * w + st + c;

  newarcs.emplace_back( nullptr , ColVariable::kNonNegative );
  auto a = & newarcs.back();
  m_af_var[ key ] = a;  // the list keeps it where it is

  put( tail , a , i ? -1 : 1 );  // out of the tail, the source sending 1
  if( i + 1 < n )                // into the head, unless it is a sink
   put( head , a , 1 );
  if( val )
   addto( & v_af_link[ i ] , a , -1 );
  }

 if( newarcs.empty() )
  return;

 add_dynamic_variables( l_af_arc , newarcs , issueMod );

 // the rows still without a LinearFunction are being built [see
 // af_generate()], those of the X having theirs first
 for( auto row : addorder ) {
  auto & coeffs = add[ row ];
  if( auto lf = static_cast< LinearFunction * >( row->get_function() ) )
   lf->add_variables( std::move( coeffs ) , issueMod );
  else {
   if( ( row >= v_af_link.data() ) && ( row < v_af_link.data() + n ) )
    coeffs.insert( coeffs.begin() ,
                   { & v_x[ row - v_af_link.data() ] , 1 } );
   row->set_function( new LinearFunction( std::move( coeffs ) , 0 ) ,
                      eNoMod );
   }
  }

 std::list< FRowConstraint > rows;
 for( auto v : neworder ) {
  rows.emplace_back();
  auto & r = rows.back();
  r.set_function( new LinearFunction( std::move( newrows[ v ] ) , 0 ) ,
                  eNoMod );
  r.set_both( 0 , eNoMod );
  m_af_flow[ v ] = & r;
  }
 // the new rows only have new arcs, which are 0 in any solution of before:
 // no solution is cut away, and the formulation only grows
 add_dynamic_constraints( l_af_flow , rows , issueMod ,
                          Modification::eModCnsSet );

 }  // end( BinaryKnapsackBlock::af_add_arcs )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::af_no_change( const char * method ) const
{
 if( f_form && ( AR & HasCns ) )
  throw( std::logic_error( std::string( "BinaryKnapsackBlock::" ) + method +
                           ": not possible with the arc-flow formulation" ) );
 }

/*--------------------------------------------------------------------------*/
//change only this for modification?? add Integrality modification

void BinaryKnapsackBlock::guts_of_add_Modification( c_p_Mod mod ,
                ChnlName chnl )
{
 // C05FunctionModLinRngd - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( auto tmod = dynamic_cast< const C05FunctionModLinRngd * >( mod ) ) { 
  // the change may concern the objective function or the constraint
  // check which one it is
  auto lf = dynamic_cast< LinearFunction * >( tmod->function() );
  if( ! lf )
   throw( std::invalid_argument( "BinaryKnapsackBlock::"
          "guts_of_add_Modification: invalid Modification to Linear Function"
          ) );

  int range_size = tmod->range().second - tmod->range().first;

  if( AR & HasObj ) {  // if the AR of the objective exists
   // get the objective function
   auto lfo = dynamic_cast< LinearFunction * >( f_obj.get_function() ); 
   // and check if the modification is on the objective  
   if( lf == lfo ) {
    // vector of new profits 
    doubleVec new_profits( range_size );  
    dblVec_it npi = new_profits.begin(); 
    // get the values of the new profits from coefficients of lf
    for( Index i = tmod->range().first ; i < tmod->range().second ; i++ )
     ( * npi++ ) = lf->get_coefficient( i );

    chg_profits( new_profits , tmod->range() ,
     make_par( eNoBlck , chnl ) , eDryRun );
    return;
    }   
   }

  if( AR & HasCns ) {  // if the AR of the constraint exists
   // get the constraint 
   auto lfc = dynamic_cast< LinearFunction * >( f_cnst.get_function() ); 
   // and check if the modification is on the constraint  
   if( lf == lfc ) {
    // vector of new weights 
    doubleVec new_weights( range_size ); 
    dblVec_it nwi = new_weights.begin();
    // get the values of the new weights from coefficients of lf
    for( Index i = tmod->range().first ; i < tmod->range().second ; i++ )
     ( * nwi++ ) = lf->get_coefficient( i );

    chg_weights( new_weights , tmod->range() ,
     make_par( eNoBlck , chnl ) , eDryRun );
    return;
    }
   }

  throw( std::invalid_argument( "BinaryKnapsackBlock::"
                                "guts_of_add_Modification: illegal "
                                "Modification to Linear Function" ) );
  }

 // C05FunctionModLinSbst - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( auto tmod = dynamic_cast< const C05FunctionModLinSbst * >( mod ) ) {
  // the change may concern the objective function or the constraint
  // check which one it is
  auto lf = dynamic_cast< LinearFunction * >( tmod->function() );
  if( ! lf )
   throw( std::invalid_argument( "BinaryKnapsackBlock::"
          "guts_of_add_Modification: invalid Modification to Linear Function"
          ) );

  if( AR & HasObj ) {  // if the AR of the objective exists
   // get the objective function
   auto lfo = dynamic_cast< LinearFunction * >( f_obj.get_function() ); 
   // and check if the modification is on the objective  
    if( lf == lfo ) {
     // vector of new profits 
     doubleVec new_profits( tmod->subset().size() );
     dblVec_it npi = new_profits.begin();   
     // get the values of the new profits from coefficients of lf
     for( auto i : tmod->subset() )
      ( * npi++ ) = lf->get_coefficient( i );

     chg_profits( new_profits , Subset( tmod->subset() ) , true , 
                  make_par( eNoBlck , chnl ) , eDryRun );
     return;
     }
   }

  if( AR & HasCns ) {  // if the AR of the constraint exists
   // get the constraint 
   auto lfc = dynamic_cast< LinearFunction * >( f_cnst.get_function() ); 
   // and check if the modification is on the constraint  
    if( lf == lfc ) {
     // vector of new weights 
     doubleVec new_weights( tmod->subset().size() );  
     dblVec_it nwi = new_weights.begin();
     // get the values of the new weights from coefficients of lf
     for( auto i : tmod->subset() )
      ( * nwi++ ) = lf->get_coefficient( i );

     chg_weights( new_weights , Subset( tmod->subset() ) , true , 
                  make_par( eNoBlck , chnl ) , eDryRun );
     return;
     }
   }

  throw( std::invalid_argument( "BinaryKnapsackBlock::"
                                "guts_of_add_Modification: illegal "
                                "Modification to Linear Function" ) );
  }

 // RowConstraintMod - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( auto tmod = dynamic_cast< const RowConstraintMod * >( mod ) ) {
  if( ! ( AR & HasCns ) )
   throw( std::invalid_argument( "BinaryKnapsackBlock::"
                                 "guts_of_add_Modification: Modification to "
                                 "non-constructed constraint" ) );
 
   auto cp = dynamic_cast< FRowConstraint * >( tmod->constraint() );
   if( ! cp )
    throw( std::invalid_argument( "BinaryKnapsackBlock::"
                                  "guts_of_add_Modification: invalid "
                                  "Modification to Constraint" ) );

  if( tmod->type() == RowConstraintMod::eChgRHS ) {
   chg_capacity( cp->get_rhs(), make_par( eNoBlck , chnl ) , eDryRun );
   return; 
   }

  throw( std::invalid_argument( "BinaryKnapsackBlock::"
                                "guts_of_add_Modification: illegal "
                                "Modification to Constraint" ) );
  }

 // VariableMod - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - 
 if( auto tmod = dynamic_cast< const VariableMod * >( mod ) ) {
  auto xi = dynamic_cast< ColVariable * const >( tmod->variable() );
  if( ! xi )
   throw( std::logic_error( "BinaryKnapsackBlock::guts_of_add_Modification: "
                            "Modification to wrong type of Variable" ) );

  int i = p2i_x( xi );

  auto new_state = tmod->new_state();  // get new state of the variable
  if( ( ! ColVariable::is_unitary( new_state ) ) ||
      ( ! ColVariable::is_positive( new_state ) ) )
   throw( std::invalid_argument( "BinaryKnapsackBlock::"
                                 "guts_of_add_Modification: invalid "
                                 "ColVariable Modification" ) );

  auto old_state = tmod->old_state();  // get old state of the variable

  // if the "state of fixing" has changed- - - - - - - - - - - - - - - - - - -
  if( Variable::is_fixed( new_state ) != Variable::is_fixed( old_state ) ) {
   
   if( Variable::is_fixed( new_state ) ) 
    fix_x( xi->get_value() , i , make_par( eNoBlck , chnl ) , eDryRun );
   else
    unfix_x( i , make_par( eNoBlck , chnl ) , eDryRun );
  
   }
  
  // if the Integrality has changed- - - - - - - - - - - - - - - - - - - - - - 
  if( ColVariable::is_integer( new_state ) !=
      ColVariable::is_integer( old_state ) )
   chg_integrality( ColVariable::is_integer( new_state ) , i ,
        make_par( eNoBlck , chnl ) , eDryRun );

  return;
  }

 // ObjectiveMod - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 if( auto tmod = dynamic_cast< const ObjectiveMod * >( mod ) ) {
  if( ! ( AR & HasObj ) )  // check if the objective exists
   throw( std::invalid_argument( "BinaryKnapsackBlock::"
                                 "guts_of_add_Modification: Modification to "
                                 "non-constructed objective" ) );

  auto obj = dynamic_cast< Objective * >( & f_obj );
  if( tmod->of() == obj ) {
   bool sense = tmod->type() == Objective::eMax ? 1 : 0;
   set_objective_sense( sense , make_par( eNoBlck , chnl ) , eDryRun );
   return;
   }

  throw( std::invalid_argument( "BinaryKnapsackBlock::"
                                "guts_of_add_Modification: Modification to "
                                "the wrong objective" ) );
  }

 // FunctionModVars - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // the LinearFunction of the Objective and that of the Constraint have one
 // term per item, in the order of the items, which is how a change of their
 // coefficients is translated into the data [see above] and the other way
 // round: a Variable added to or removed from them cannot be translated
 if( auto tmod = dynamic_cast< const FunctionModVars * >( mod ) ) {
  const auto f = tmod->function();
  if( ( ( AR & HasObj ) && ( f == f_obj.get_function() ) ) ||
      ( ( AR & HasCns ) && ( f == f_cnst.get_function() ) ) )
   throw( std::invalid_argument( "BinaryKnapsackBlock::"
                                 "guts_of_add_Modification: a Variable "
                                 "added to or removed from the Objective or "
                                 "the Constraint, which have one term per "
                                 "item: its coefficient is to be changed "
                                 "instead" ) );
  return;
  }

 // any other Modification leaves the data as they are: every Modification
 // comes here [see add_Modification()], so one not known is no error

}  // end( BinaryKnapsackBlock::guts_of_add_Modification )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackBlock::compute_conditional_bounds( void )
{
 f_cond_lower = 0;
 f_cond_upper = 0;

 for( Index i = 0 ; i < get_NItems() ; i++ ) { 
  double w = v_W[ i ];                        // weight of the current item
  double p = f_sense ? v_P[ i ] : -v_P[ i ];  // profit of the current item

  // fixed items are worth what they are fixed to
  if( v_fxd[ i ] == 1 )
   continue;
  if( v_fxd[ i ] == 2 ) {
   f_cond_lower += p;
   f_cond_upper += p;
   continue;
   }

  // items contained in the optimal solution
  if( ( w <= 0 ) && ( p >= 0 ) ) {
   f_cond_lower += p;                
   f_cond_upper += p;  
   continue;
   }

  // items not contained in the optimal solution
  if( ( w >= 0 ) && ( p <= 0 ) )
   continue;

  // remaining items
  if( p > 0 )
   f_cond_upper += p;
  else 
   f_cond_lower += p;
  }

 // if it is a minimization problem
 if( ! f_sense ) {
  f_cond_lower = -f_cond_lower;
  f_cond_upper = -f_cond_upper;
  std::swap( f_cond_lower , f_cond_upper );  
  }
 }

/*--------------------------------------------------------------------------*/
/*------------------- METHODS OF BinaryKnapsackSolution --------------------*/
/*--------------------------------------------------------------------------*/

void BinaryKnapsackSolution::deserialize( const netCDF::NcGroup & group )
{ 
 netCDF::NcDim ni = group.getDim( "n" );
 if( ni.isNull() )
  v_x.clear();
 else {
  netCDF::NcVar bx = group.getVar( "x" );
  if( bx.isNull() )
   v_x.clear();
  else {
   v_x.resize( ni.getSize() );
   bx.getVar( v_x.data() );
   }
  }
 }  // end( BinaryKnapsackSolution::deserialize )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackSolution::read( const Block * const block )
{
 auto BKB = dynamic_cast< const BinaryKnapsackBlock * >( block );
 if( ! BKB )
  throw( std::invalid_argument( "BinaryKnapsackSolution::read: "
                                "block is not a BinaryKnapsackBlock" ) );

 v_x.resize( BKB->get_NItems() );

 auto vxi = v_x.begin();

 for( auto & xi : BKB->v_x ) 
  *(vxi++) = static_cast< double >( xi.get_value() );
 }

/*--------------------------------------------------------------------------*/

void BinaryKnapsackSolution::write( Block * const block )
{
 auto BKB = dynamic_cast< BinaryKnapsackBlock * >( block );
 if( ! BKB )
  throw( std::invalid_argument( "BinaryKnapsackSolution::write: "
                                "block is not a BinaryKnapsackBlock" ) );

 if( ! v_x.empty() ) {
  if( v_x.size() < BKB->get_NItems() )
   throw( std::invalid_argument( "BinaryKnapsackSolution::write: "
                                 "incompatible variables size" ) );

  auto vxi = v_x.begin();
  for( auto & xi : BKB->v_x )
   xi.set_value( *(vxi++) );
  }
 }

/*--------------------------------------------------------------------------*/

void BinaryKnapsackSolution::serialize( netCDF::NcGroup & group ) const
{
 if( ! v_x.empty() ) {

  // always call the method of the base class first
  Solution::serialize( group );
  
  netCDF::NcDim ni = group.addDim( "n" , v_x.size() ); 
  ( group.addVar( "x" , netCDF::NcDouble() , ni ) ).putVar( v_x.data() );
  }
 }

/*--------------------------------------------------------------------------*/

void BinaryKnapsackSolution::print( std::ostream & output ) const
{
 for( Index i = 0 ; i < v_x.size() ; ++i )
  output << "x" << i << ": " << v_x[ i ] << std::endl;
 }

/*--------------------------------------------------------------------------*/

BinaryKnapsackSolution * BinaryKnapsackSolution::scale( double factor ) const
{
 auto * sol = BinaryKnapsackSolution::clone( true );

 if( ! v_x.empty() )
  for( Index i = 0 ; i < v_x.size() ; i++ )
   sol->v_x[ i ] = v_x[ i ] * factor;

 return( sol );
 }

/*--------------------------------------------------------------------------*/

void BinaryKnapsackSolution::sum( const Solution * solution , 
                                  double multiplier )
{
 auto BKB = dynamic_cast< const BinaryKnapsackSolution * >( solution );
 if( ! BKB )
  throw( std::invalid_argument( "BinaryKnapsackSolution::sum: "
                                "solution is not a BinaryKnapsackSolution" ) );

 if( ! v_x.empty() ) {
  if( v_x.size() != BKB->v_x.size() )
   throw( std::invalid_argument( "BinaryKnapsackSolution::sum: "
                                 "incompatible variables size" ) );
  
  for( Index i = 0 ; i < v_x.size() ; i++ )
   v_x[ i ] += BKB->v_x[ i ] * multiplier;
  }
 }

/*--------------------------------------------------------------------------*/

BinaryKnapsackSolution * BinaryKnapsackSolution::clone( bool empty ) const
{
 auto * sol = new BinaryKnapsackSolution();
 
 if( empty ) {
  if( ! v_x.empty() )
   sol->v_x.resize( v_x.size() );
  }
 else 
  sol->v_x = v_x;
 
 return( sol );
 }

/*--------------------------------------------------------------------------*/
/*------------------ METHODS OF BinaryKnapsackBlockChange-------------------*/
/*--------------------------------------------------------------------------*/

Change * BinaryKnapsackBlockChange::apply( Block * block , 
                                           bool doUndo , 
                                           ModParam issueMod , 
                                           ModParam issueAMod ) {
 
 auto BKB = dynamic_cast< BinaryKnapsackBlock * >( block );
 if( ! BKB )
  throw( std::invalid_argument( "BinaryKnapsackBlockChange::apply: "
                                "Block must be a BinaryKnapsackBlock" ) );

 switch( f_type ) {
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  case eEmpty:
   throw( std::invalid_argument( "BinaryKnapsackBlockChange::apply: "
                                 "empty BinaryKnapsackBlockChange" ) );
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  case eChgSense: {

   Change * undoChg = nullptr;

   if( doUndo ) {
    std::vector< double > old_sense = { 
                 double( BKB->get_objective_sense() ==  Objective::eMax ) };
    undoChg = new BinaryKnapsackBlockChange( eChgSense , 
                               std::move( old_sense ) ); 
    }
   
   // get new objective sense
   bool new_sense = v_data[ 0 ];

   // Apply the Change to BinaryKnapsackBlock
   BKB->set_objective_sense( new_sense , issueMod , issueAMod );

   return( undoChg );
   }
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  case eChgCapacity: {

   Change * undoChg = nullptr;

   if( doUndo ) {
    std::vector< double > old_C = { BKB->get_Capacity() };
    undoChg = new BinaryKnapsackBlockChange( eChgCapacity , 
                                             std::move( old_C ) );
   }

   double new_C = v_data[ 0 ];

   // Apply the Change to BinaryKnapsackBlock
   BKB->chg_capacity( new_C , issueMod , issueAMod );
   
   return( undoChg );
   }
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  default:
   throw( std::invalid_argument( "BinaryKnapsackBlockChange::apply: "
                                 "BinaryKnapsackBlockChange type not "
                                 "supported" ) );
  }
 }

/*--------------------------------------------------------------------------*/

Change * BinaryKnapsackBlockRngdChange::apply( Block * block ,
                                               bool doUndo ,
                                               ModParam issueMod ,
                                               ModParam issueAMod ) {
 
 auto BKB = dynamic_cast< BinaryKnapsackBlock * >( block );
 if( ! BKB )
  throw( std::invalid_argument( "BinaryKnapsackBlockRngdChange::apply: "
                                "Block must be a BinaryKnapsackBlock" ) );

 switch( f_type ) {
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  case eEmpty:
   throw( std::invalid_argument( "BinaryKnapsackBlockRngdChange::apply: "
                                 "empty BinaryKnapsackBlockChange" ) );
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  case eChgWeight: {

   // check data size and range 
   if( v_data.size() != f_rng.second - f_rng.first )
    throw( std::invalid_argument( "BinaryKnapsackBlockRngdChange::apply: "
                                  "v_data.size() != range size" ) );

   Change * undoChg = nullptr;

   if( doUndo ) {
    std::vector< double > old_data( f_rng.second - f_rng.first ); 
    BKB->get_Weights( old_data.begin() , f_rng );
    undoChg = new BinaryKnapsackBlockRngdChange( eChgWeight , 
                                                 std::move( old_data ) , 
                                                 f_rng );
    }

   // Change data
   BKB->chg_weights( Block::MF_dbl_sp( v_data ) , f_rng , issueMod ,
                     issueAMod );

   return( undoChg );
   }
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  case eChgProfit: {
  
   // check data size and range 
   if( v_data.size() != f_rng.second - f_rng.first )
    throw( std::invalid_argument( "BinaryKnapsackBlockRngdChange::apply: "
                                  "v_data.size() != range size" ) );

   Change * undoChg = nullptr;

   if( doUndo ) {
    std::vector< double > old_data( f_rng.second - f_rng.first );
    BKB->get_Profits( old_data.begin() , f_rng );
    undoChg = new BinaryKnapsackBlockRngdChange( eChgProfit , 
                                                 std::move( old_data ) , 
                                                 f_rng );
    }
  
   // Change data
   BKB->chg_profits( Block::MF_dbl_sp( v_data ) , f_rng , issueMod ,
                     issueAMod );

   return( undoChg );
   }
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  case eChgIntegrality: {
  
   // check data size and range 
   if( v_data.size() != f_rng.second - f_rng.first )
    throw( std::invalid_argument( "BinaryKnapsackBlockRngdChange::apply: "
                                  "v_data.size() != range size" ) );

   Change * undoChg = nullptr;

   if( doUndo ) {
    std::vector< bool > old_int( f_rng.second - f_rng.first );
    BKB->get_Integrality( old_int.begin() , f_rng );
    std::vector< double > old_data( old_int.begin() , old_int.end() );
    undoChg = new BinaryKnapsackBlockRngdChange( eChgIntegrality , 
                                                 std::move( old_data ) , 
                                                 f_rng );
    }
  
   // Change data (cast to bool first)
   std::vector< bool > new_int( v_data.begin() , v_data.end() );
   BKB->chg_integrality( new_int.begin() , f_rng , issueMod , issueAMod );

   return( undoChg );
   }
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  case eFixX: {

   // check data size and range 
   if( v_data.size() != f_rng.second - f_rng.first )
    throw( std::invalid_argument( "BinaryKnapsackBlockRngdChange::apply: "
                                  "v_data.size() != range size" ) );

   // if some of the variables are already fixed, throw an exception. This is
   // needed to provide an undo change 
   for( Index i = f_rng.first ; i < f_rng.second ; ++i ) {
    if( BKB->is_fixed( i ) )
     throw( std::invalid_argument( "BinaryKnapsackBlockRngdChange::"
                                   "apply: variable " + std::to_string( i ) +
                                   " already fixed" ) );
    }

   Change * undoChg = nullptr;

   if( doUndo ){
    std::vector< double > old_data;
    undoChg = new BinaryKnapsackBlockRngdChange( eUnfixX , 
                                          std::move( old_data ) , f_rng );
    }
   
   // Change data
   std::vector< bool > new_x( v_data.begin() , v_data.end() ); 
   BKB->fix_x( new_x.begin() , f_rng , issueMod , issueAMod );

   return( undoChg );
   }
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  case eUnfixX: {

   // if some of the variables are not fixed, throw an exception. This is
   // needed to provide an undo change 
   for( Index i = f_rng.first ; i < f_rng.second ; ++i ) {
    if( ! BKB->is_fixed( i ) )
     throw( std::invalid_argument( "BinaryKnapsackBlockRngdChange::"
                                   "apply: variable " + std::to_string( i ) +
                                   " is not fixed" ) );
    }

   Change * undoChg = nullptr;

   if( doUndo ) {
    std::vector< double > old_data( f_rng.second - f_rng.first );
    BKB->get_x( old_data.begin() , f_rng );
    undoChg = new BinaryKnapsackBlockRngdChange( eFixX , 
                                                 std::move( old_data ) ,
                                                 f_rng );
    }

   // Change data
   BKB->unfix_x( f_rng , issueMod , issueAMod );

   return( undoChg );
   }
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  default:
   throw( std::invalid_argument( "BinaryKnapsackBlockRngdChange::apply: "
                                 "BinaryKnapsackBlockChange type not "
                                 "supported" ) );
  }

 }

/*--------------------------------------------------------------------------*/

Change * BinaryKnapsackBlockSbstChange::apply( Block * block ,
                                               bool doUndo ,
                                               ModParam issueMod ,
                                               ModParam issueAMod ) {

 auto BKB = dynamic_cast< BinaryKnapsackBlock * >( block );
 if( ! BKB )
  throw( std::invalid_argument( "BinaryKnapsackBlockSbstChange::apply: "
                                "Block must be a BinaryKnapsackBlock" ) );

 switch( f_type ) {
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  case eEmpty:
   throw( std::invalid_argument( "BinaryKnapsackBlockSbstChange::apply: "
                                 "empty BinaryKnapsackBlockChange" ) );
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  case eChgWeight: {

   // check data size and subset size 
   if( v_data.size() != v_nms.size() )
    throw( std::invalid_argument( "BinaryKnapsackBlockSbstChange::apply: "
                                  "v_data.size() != v_nms.size()" ) );

   Change * undoChg = nullptr;

   if( doUndo ) {
    std::vector< double > old_data( v_nms.size() );
    BKB->get_Weights( old_data.begin() , Subset( v_nms ) );
    undoChg = new BinaryKnapsackBlockSbstChange( eChgWeight , 
                                                 std::move( old_data ) , 
                                                 Subset( v_nms ) );
    }
   
   // Change data
   BKB->chg_weights( Block::MF_dbl_sp( v_data ) , Subset( v_nms ) , false ,
                     issueMod , issueAMod );

   return( undoChg );
   }
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  case eChgProfit: {

   // check data size and subset size 
   if( v_data.size() != v_nms.size() )
    throw( std::invalid_argument( "BinaryKnapsackBlockSbstChange::apply: "
                                  "v_data.size() != v_nms.size()" ) );

   Change * undoChg = nullptr;

   if( doUndo ) {
    std::vector< double > old_data( v_nms.size() );
    BKB->get_Profits( old_data.begin() , Subset( v_nms ) );
    undoChg = new BinaryKnapsackBlockSbstChange( eChgProfit , 
                                                 std::move( old_data ) ,
                                                 Subset( v_nms ) );
    }

   // Change data
   BKB->chg_profits( Block::MF_dbl_sp( v_data ) , Subset( v_nms ) , false ,
                     issueMod , issueAMod );

   return( undoChg );
   }
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  case eChgIntegrality: {

   // check data size and subset size 
   if( v_data.size() != v_nms.size() )
    throw( std::invalid_argument( "BinaryKnapsackBlockSbstChange::apply: "
                                  "v_data.size() != v_nms.size()" ) );
   
   Change * undoChg = nullptr;

   if( doUndo ) {
    std::vector< bool > old_int( v_nms.size() ); 
    BKB->get_Integrality( old_int.begin() , Subset( v_nms ) );
    std::vector< double > old_data( old_int.begin() , old_int.end() );
    undoChg = new BinaryKnapsackBlockSbstChange( eChgIntegrality , 
                                                 std::move( old_data ) ,
                                                 Subset( v_nms ) );
    }

   // Change data (cast to bool first)
   std::vector< bool > new_int( v_data.begin() , v_data.end() );
   BKB->chg_integrality( new_int.begin() , Subset( v_nms ) , false ,
                         issueMod , issueAMod );

   return( undoChg );
   }
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  case eFixX: {

   // check data size and subset size 
   if( v_data.size() != v_nms.size() )
    throw( std::invalid_argument( "BinaryKnapsackBlockSbstChange::apply: "
                                  "v_data.size() != v_nms.size()" ) );

   // if some of the variables are already fixed, throw an exception. This is
   // needed to provide an undo change 
   for( Index i : v_nms ) {
    if( BKB->is_fixed( i ) )
     throw( std::invalid_argument( "BinaryKnapsackBlockSbstChange::"
                                   "apply: variable " + std::to_string( i ) +
                                   " already fixed" ) );
    }

   Change * undoChg = nullptr;

   if( doUndo ){
    std::vector< double > old_data;
    undoChg = new BinaryKnapsackBlockSbstChange( eUnfixX , 
                                                 std::move( old_data ) , 
                                                 Subset( v_nms ) );
    }
   
   // Change data
   std::vector< bool > new_x( v_data.begin() , v_data.end() ); 
   BKB->fix_x( new_x.begin() , Subset( v_nms ) , false , issueMod ,
               issueAMod );

   return( undoChg );
   }
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  case eUnfixX: {

   // if some of the variables are not fixed, throw an exception. This is
   // needed to provide an undo change 
   for( Index i : v_nms ) {
    if( ! BKB->is_fixed( i ) )
     throw( std::invalid_argument( "BinaryKnapsackBlockSbstChange::"
                                   "apply: variable " + std::to_string( i ) +
                                   " is not fixed" ) );
    }

   Change * undoChg = nullptr;

   if( doUndo ) {
    std::vector< double > old_data( v_nms.size() );
    BKB->get_x( old_data.begin() , Subset( v_nms ) );
    undoChg = new BinaryKnapsackBlockSbstChange( eFixX , 
                                                 std::move( old_data ) ,
                                                 Subset( v_nms ) );
    }


   // Change data
   BKB->unfix_x( Subset( v_nms ) , false , issueMod , issueAMod );

   return( undoChg );
   }
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  default:
   throw( std::invalid_argument( "BinaryKnapsackBlockSbstChange::apply: "
                                 "BinaryKnapsackBlockChange type not "
                                 "supported" ) );
  }
 }

/*--------------------------------------------------------------------------*/
/*------------------- End File BinaryKnapsackBlock.cpp ---------------------*/
/*--------------------------------------------------------------------------*/

