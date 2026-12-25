/*--------------------------------------------------------------------------*/
/*--------------------- File BinaryKnapsackSolver.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the *abstract* class BinaryKnapsackSolver: the raw
 * mirror of the BinaryKnapsackBlock instance with its incremental update
 * under Modification, the normalized (positive, maximisation) core, and the
 * continuous (Dantzig) relaxation of the latter.
 *
 * \author Federica Di Pasquale \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * Copyright &copy by Antonio Frangioni, Federica Di Pasquale, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>
#include <cmath>
#include <numeric>
#include <typeinfo>

#include "BinaryKnapsackSolver.h"

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/

namespace {

/// a scoped active lock on f_mod_lock
/** It spins on the flag until it sets it and clears it when it is destroyed,
 * so that the flag is given back however the scope is left, also by an
 * exception (say, the std::bad_alloc of a push_back()). */

class ModLock {
 public:
  explicit ModLock( std::atomic_flag & flag ) : f_flag( flag ) {
   while( f_flag.test_and_set( std::memory_order_acquire ) )
    ;
   }

  ModLock( const ModLock & ) = delete;
  ModLock & operator=( const ModLock & ) = delete;

  ~ModLock() { f_flag.clear( std::memory_order_release ); }

 private:
  std::atomic_flag & f_flag;  ///< the flag that is held
 };

}  // end( anonymous namespace )

/*--------------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/

void BinaryKnapsackSolver::set_Block( Block * block )
{
 if( block == f_Block )       // nothing to do
  return;

 Solver::set_Block( block );  // attach to the new Block

 f_reload = false;            // the reload is done right here
 f_changed = true;
 f_pending.store( true , std::memory_order_release );

 load();                      // load the raw mirror of the instance
 }

/*--------------------------------------------------------------------------*/
/*------------- METHODS FOR ADDING / REMOVING / CHANGING DATA --------------*/
/*--------------------------------------------------------------------------*/

void BinaryKnapsackSolver::add_Modification( sp_Mod & mod )
{
 if( f_no_Mod )
  return;

 ModLock lck( f_mod_lock );  // also if push_back() throws

 // if NBModification, clear the queue and have the raw mirror reloaded
 // by the next update_instance(): the Block is not read here, where the
 // spin is held and whoever has changed the Block may still be owning it
 if( std::dynamic_pointer_cast< NBModification >( mod ) ) {
  v_mod.clear();
  f_reload = true;
  }
 else
  v_mod.push_back( mod );
 f_pending.store( true , std::memory_order_release );

 }  // end( BinaryKnapsackSolver::add_Modification )

/*--------------------------------------------------------------------------*/
/*--------------------------- PROTECTED METHODS ----------------------------*/
/*--------------------------------------------------------------------------*/

bool BinaryKnapsackSolver::drain_Modification( void )
{
 // drain the queue into a temporary list under the lock - - - - - - - - - -

 Lst_sp_Mod v_mod_tmp;
 bool reload;
 bool changed;
 {
  ModLock lck( f_mod_lock );

  if( ( ! f_changed ) && ( ! f_reload ) && v_mod.empty() )
   return( false );

  v_mod_tmp.splice( v_mod_tmp.end() , v_mod );

  reload = f_reload;
  changed = reload || f_changed || ( ! v_mod_tmp.empty() );
  f_changed = false;
  f_reload = false;
  f_pending.store( false , std::memory_order_release );
  }

 // reload the raw mirror after an NBModification - - - - - - - - - - - - - -
 // load() reads the current value of everything, hence the Modification
 // queued after the NBModification have nothing to add; if it throws, the
 // reload is still to be done at the next call

 if( reload ) {
  try {
   load();
   }
  catch( ... ) {
   {
    ModLock lck( f_mod_lock );
    f_reload = true;
    f_pending.store( true , std::memory_order_release );
    }
   throw;
   }

  return( true );
  }

 // apply the changes to the raw mirror - - - - - - - - - - - - - - - - - - -
 // the mirror is raw (original signs and sense) and each change re-reads the
 // CURRENT Block value, so the scan is single-pass and order-insensitive

 auto BKB = static_cast< BinaryKnapsackBlock * >( f_Block );

 for( const auto & mod : v_mod_tmp ) {

  // BinaryKnapsackBlockMod - - - - - - - - - - - - - - - - - - - - - - - - -
  const auto tmod = dynamic_cast< BinaryKnapsackBlockMod * >( mod.get() );
  if( ! tmod )
   continue;                  // not a physical Modification

  switch( tmod->type() ) {

   case( BinaryKnapsackBlockMod::eChgCapacity ):
    if( f_norm_valid ) {     // f_Cd is f_Cap less the taken weight
     const double cap = BKB->get_Capacity();
     if( ( cap != std::floor( cap ) ) || ( std::abs( cap ) > 0x1p52 ) )
      f_exact = false;
     f_Cd += cap - f_Cap;
     }
    f_Cap = BKB->get_Capacity();
    break;

   case( BinaryKnapsackBlockMod::eChgSense ):
    f_sense = ( BKB->get_objective_sense() == Objective::eMax );
    f_ord_valid = false;
    f_norm_valid = false;
    break;

   default:

    // BinaryKnapsackBlockRngdMod - - - - - - - - - - - - - - - - - - - - - -
    if( const auto rmod = dynamic_cast< BinaryKnapsackBlockRngdMod * >(
                                                                 mod.get() ) )
     for( Index i = rmod->rng().first ; i < rmod->rng().second ; ++i )
      switch( tmod->type() ) {
       case( BinaryKnapsackBlockMod::eChgProfit ):
        v_P[ i ] = BKB->get_Profit( i );
        f_ord_valid = f_norm_valid = false; break;
       case( BinaryKnapsackBlockMod::eChgWeight ):
        v_W[ i ] = BKB->get_Weight( i );
        f_ord_valid = f_norm_valid = false; break;
       case( BinaryKnapsackBlockMod::eChgIntegrality ):
        v_I[ i ] = BKB->get_Integrality( i ); break;
       case( BinaryKnapsackBlockMod::eFixX ):
       case( BinaryKnapsackBlockMod::eUnfixX ):
        set_fixing( i , BKB->get_fxd()[ i ] ); break;
       default: break;
       }

    // BinaryKnapsackBlockSbstMod - - - - - - - - - - - - - - - - - - - - - -
    if( const auto smod = dynamic_cast< BinaryKnapsackBlockSbstMod * >(
                                                                 mod.get() ) )
     for( auto i : smod->nms() )
      switch( tmod->type() ) {
       case( BinaryKnapsackBlockMod::eChgProfit ):
        v_P[ i ] = BKB->get_Profit( i );
        f_ord_valid = f_norm_valid = false; break;
       case( BinaryKnapsackBlockMod::eChgWeight ):
        v_W[ i ] = BKB->get_Weight( i );
        f_ord_valid = f_norm_valid = false; break;
       case( BinaryKnapsackBlockMod::eChgIntegrality ):
        v_I[ i ] = BKB->get_Integrality( i ); break;
       case( BinaryKnapsackBlockMod::eFixX ):
       case( BinaryKnapsackBlockMod::eUnfixX ):
        set_fixing( i , BKB->get_fxd()[ i ] ); break;
       default: break;
       }
   }
  }  // end( for( mod ) )

 return( changed );

 }  // end( BinaryKnapsackSolver::drain_Modification )

/*--------------------------------------------------------------------------*/

bool BinaryKnapsackSolver::pending_changes( void )
{
 ModLock lck( f_mod_lock );
 return( f_changed || f_reload || ( ! v_mod.empty() ) );
 }

/*--------------------------------------------------------------------------*/

void BinaryKnapsackSolver::normalize_instance( void )
{
 c_w.clear();  c_p.clear();  c_orig.clear();  c_comp.clear();
 cc_w.clear(); cc_p.clear(); cc_orig.clear(); cc_comp.clear();
 c_w.reserve( f_N );  c_p.reserve( f_N );
 c_orig.reserve( f_N );  c_comp.reserve( f_N );

 f_x.assign( f_N , 0 );

 // (the members read and summed in the loop are kept in locals, which the
 // stores into the vectors cannot alias)
 const bool sense = f_sense;
 const bool rlx = f_relax_data;
 double base = 0;
 double Cd = f_Cap;

 if( rlx ) {
  n_w.resize( f_N );
  n_p.resize( f_N );
  n_comp.resize( f_N );
  n_in.assign( f_N , 0 );
  n_cls.resize( f_N );
  }

 // the sums of f_base and f_Cd are exact when all the data are integer and
 // the absolute values add up to less than 2^52
 double tot = std::abs( f_Cap );
 bool integer = ( f_Cap == std::floor( f_Cap ) );

 for( Index i = 0 ; i < f_N ; ++i ) {

  // normalise the profit to a maximisation problem
  const double p = sense ? v_P[ i ] : - v_P[ i ];
  const double w = v_W[ i ];

  // per-item normalized data for the cached efficiency order; for items
  // not entering the relaxation (n_in == 0) the values are immaterial
  if( rlx ) {
   const bool cmp = ( w < 0 ) && ( p < 0 );
   n_w[ i ] = cmp ? -w : w;
   n_p[ i ] = cmp ? -p : p;
   n_comp[ i ] = cmp;
   n_cls[ i ] = ( ( w >= 0 ) && ( p <= 0 ) ) ? 0 :
                ( ( ( w <= 0 ) && ( p >= 0 ) ) ? 1 : ( cmp ? 2 : 3 ) );
   integer = integer && ( p == std::floor( p ) ) && ( w == std::floor( w ) );
   tot += std::abs( p ) + std::abs( w );
   }

  // fixed variables: honour the fixing, fold into base profit / capacity
  if( v_fxd[ i ] == 1 ) {
   f_x[ i ] = 0;
   continue;
   }
  if( v_fxd[ i ] == 2 ) {
   f_x[ i ] = 1; base += p; Cd -= w;
   continue;
   }

  // sign-based pre-fixing
  if( ( w >= 0 ) && ( p <= 0 ) )                 // never profitable: drop
   { f_x[ i ] = 0; continue; }
  if( ( w <= 0 ) && ( p >= 0 ) )                 // always taken: enlarges C
   { f_x[ i ] = 1; base += p; Cd -= w; continue; }

  if( ( w < 0 ) && ( p < 0 ) ) {                 // complement: tentatively
   base += p; Cd -= w;                       //  take it, the core toggle
   if( rlx )                                     //  undoes it ( x = 1 - y )
    n_in[ i ] = 1;
   if( v_I[ i ] )
    { c_w.push_back( -w ); c_p.push_back( -p );
      c_orig.push_back( i ); c_comp.push_back( 1 ); }
   else
    { cc_w.push_back( -w ); cc_p.push_back( -p );
      cc_orig.push_back( i ); cc_comp.push_back( 1 ); }
   continue;
   }

  // genuine free item with positive weight and profit
  if( rlx )
   n_in[ i ] = 1;
  if( v_I[ i ] )
   { c_w.push_back( w ); c_p.push_back( p );
     c_orig.push_back( i ); c_comp.push_back( 0 ); }
  else
   { cc_w.push_back( w ); cc_p.push_back( p );
     cc_orig.push_back( i ); cc_comp.push_back( 0 ); }
  }
 f_base = base;
 f_Cd = Cd;
 f_norm_valid = true;
 f_fix_steps = 0;
 f_fr_valid = 0;  // n_in is written anew
 drop_fixing_queue();
 f_exact = f_relax_data && integer && ( tot < 0x1p52 );

 }  // end( BinaryKnapsackSolver::normalize_instance )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackSolver::refresh_fixings( void )
{
 f_base = 0;
 f_Cd = f_Cap;

 for( Index i = 0 ; i < f_N ; ++i ) {

  const double p = f_sense ? v_P[ i ] : - v_P[ i ];
  const double w = v_W[ i ];

  // fixed variables: honour the fixing, fold into base profit / capacity
  if( v_fxd[ i ] == 1 ) {
   f_x[ i ] = 0; n_in[ i ] = 0;
   continue;
   }
  if( v_fxd[ i ] == 2 ) {
   f_x[ i ] = 1; f_base += p; f_Cd -= w; n_in[ i ] = 0;
   continue;
   }

  // sign-based pre-fixing
  if( ( w >= 0 ) && ( p <= 0 ) )                 // never profitable: drop
   { f_x[ i ] = 0; n_in[ i ] = 0; continue; }
  if( ( w <= 0 ) && ( p >= 0 ) )                 // always taken: enlarges C
   { f_x[ i ] = 1; f_base += p; f_Cd -= w; n_in[ i ] = 0; continue; }

  if( ( w < 0 ) && ( p < 0 ) )                   // complement: tentatively
   { f_base += p; f_Cd -= w; }                   //  take it (see normalize)

  n_in[ i ] = 1;            // in the relaxation, f_x[ i ] set by the scan
  }

 f_fix_steps = 0;
 f_fr_valid = 0;  // n_in is written anew
 drop_fixing_queue();

 }  // end( BinaryKnapsackSolver::refresh_fixings )


/*--------------------------------------------------------------------------*/

Change * BinaryKnapsackSolver::apply_to_mirror(
                        const BinaryKnapsackBlockChange * chg , bool doUndo )
{
 if( ( chg->type() != BinaryKnapsackBlockChange::eFixX ) &&
     ( chg->type() != BinaryKnapsackBlockChange::eUnfixX ) )
  throw( std::invalid_argument( "BinaryKnapsackSolver::apply_to_mirror: "
                                "the Change must be an (un)fixing one" ) );

 const bool fixing = ( chg->type() == BinaryKnapsackBlockChange::eFixX );
 const auto & data = chg->data();

 // the items of a Range or of a Subset are read in place, with no virtual
 // call per item, those of any other Change through item()
 const auto run = [ & ]( Index n , auto item ,
                         const BinaryKnapsackBlockRngdChange * rchg ) {
  Change * undo = nullptr;
  if( doUndo ) {
   // the undo under the LIFO discipline: un-fixing the same items, or
   // re-fixing them to the values captured at call time; the items of a
   // range are a range for the undo too
   std::vector< double > old_data;
   old_data.reserve( n );
   for( Index k = 0 ; k < n ; ++k )
    old_data.push_back( v_fxd[ item( k ) ] == 2 ? 1 : 0 );
   const int type = fixing ? BinaryKnapsackBlockChange::eUnfixX
                           : BinaryKnapsackBlockChange::eFixX;
   if( rchg )
    undo = new BinaryKnapsackBlockRngdChange( type , std::move( old_data ) ,
                                              rchg->rng() );
   else {
    Block::Subset nms;
    nms.reserve( n );
    for( Index k = 0 ; k < n ; ++k )
     nms.push_back( item( k ) );
    undo = new BinaryKnapsackBlockSbstChange( type , std::move( old_data ) ,
                                              std::move( nms ) );
    }
   }

  for( Index k = 0 ; k < n ; ++k )
   set_fixing( item( k ) , fixing ? ( data[ k ] == 1 ? 2 : 1 ) : 0 );

  return( undo );
  };

 // the type is told first by the address of its type_info, which is
 // cheaper than a dynamic_cast [see GreedyRelaxationBinaryKnapsackSolver]
 auto rchg = ( & typeid( * chg ) == & typeid( BinaryKnapsackBlockRngdChange ) )
             ? static_cast< const BinaryKnapsackBlockRngdChange * >( chg )
             : nullptr;
 auto schg = ( & typeid( * chg ) == & typeid( BinaryKnapsackBlockSbstChange ) )
             ? static_cast< const BinaryKnapsackBlockSbstChange * >( chg )
             : nullptr;
 if( ( ! rchg ) && ( ! schg ) ) {
  rchg = dynamic_cast< const BinaryKnapsackBlockRngdChange * >( chg );
  if( ! rchg )
   schg = dynamic_cast< const BinaryKnapsackBlockSbstChange * >( chg );
  }

 if( rchg ) {
  const Index first = rchg->rng().first;
  return( run( rchg->rng().second - first ,
               [ first ]( Index k ) { return( first + k ); } , rchg ) );
  }
 if( schg ) {
  const auto & nms = schg->nms();
  return( run( Index( nms.size() ) ,
               [ & nms ]( Index k ) { return( nms[ k ] ); } , nullptr ) );
  }
 return( run( chg->num_items() ,
              [ chg ]( Index k ) { return( chg->item( k ) ); } , nullptr ) );

 }  // end( BinaryKnapsackSolver::apply_to_mirror )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackSolver::build_efficiency_order( void )
{
 v_ord.resize( f_N );
 std::iota( v_ord.begin() , v_ord.end() , 0 );

 // the efficiency order is that of p / w, compared by cross-multiplication
 // to avoid the divisions; this compares the ratios only if both weights are
 // positive, which is why the items that can never enter the relaxation (the
 // ones the signs alone fix, whose normalized weight is <= 0, see
 // normalize_instance()) are kept apart in index order rather than being
 // compared: with a negative weight the cross-multiplication flips, the
 // comparator stops being a strict weak ordering, and std::sort then has
 // undefined behaviour - which scrambles the order of the good items as well
 std::sort( v_ord.begin() , v_ord.end() , [ & ]( int a , int b ) {
  const bool ain = ( n_w[ a ] > 0 ) , bin = ( n_w[ b ] > 0 );
  if( ain != bin )
   return( ain );
  if( ! ain )
   return( a < b );
  return( n_p[ a ] * n_w[ b ] > n_p[ b ] * n_w[ a ] );
  } );
 v_ord_pos.resize( f_N );
 for( Index k = 0 ; k < f_N ; ++k )
  v_ord_pos[ v_ord[ k ] ] = k;
 v_fr_w.assign( f_N + 1 , 0 );
 v_fr_p.assign( f_N + 1 , 0 );
 f_fr_valid = 0;

 // the upper envelope of the lines a + m rho = +-( p_i - rho w_i ) of the
 // items that can enter the relaxation, those of positive weight: the lines
 // by increasing slope, of equal slope the highest only, a line being
 // dropped when the next one overtakes the one before it no later than it;
 // one of all the items, the group 0, and one of the items of each block of
 // MarginBlock consecutive indices, the group 1 + i / MarginBlock of item i
 v_env_m.clear();
 v_env_a.clear();
 v_env_x.clear();
 v_env_beg.assign( 1 , 0 );
 v_env_xbeg.assign( 1 , 0 );
 std::vector< std::pair< double , double > > lines;
 lines.reserve( 2 * f_N );
 const auto envelope = [ & ]( Index first , Index last ) {
  lines.clear();
  for( Index i = first ; i < last ; ++i )
   if( n_w[ i ] > 0 ) {
    lines.emplace_back( -n_w[ i ] , n_p[ i ] );
    lines.emplace_back( n_w[ i ] , -n_p[ i ] );
    }
  std::sort( lines.begin() , lines.end() );
  const std::size_t b = v_env_m.size();
  const std::size_t xb = v_env_x.size();
  const auto cross = [ this ]( std::size_t k , double m , double a ) {
   return( ( v_env_a[ k ] - a ) / ( m - v_env_m[ k ] ) );
   };
  for( std::size_t k = 0 ; k < lines.size() ; ++k ) {
   const auto [ m , a ] = lines[ k ];
   if( ( k + 1 < lines.size() ) && ( lines[ k + 1 ].first == m ) )
    continue;  // a higher line of the same slope next
   while( v_env_m.size() > b ) {
    const double x = cross( v_env_m.size() - 1 , m , a );
    if( ( v_env_x.size() == xb ) || ( x > v_env_x.back() ) ) {
     v_env_x.push_back( x );
     break;
     }
    v_env_m.pop_back();
    v_env_a.pop_back();
    v_env_x.pop_back();
    }
   v_env_m.push_back( m );
   v_env_a.push_back( a );
   }
  v_env_beg.push_back( v_env_m.size() );
  v_env_xbeg.push_back( v_env_x.size() );
  };
 envelope( 0 , f_N );
 for( Index first = 0 ; first < f_N ; first += MarginBlock )
  envelope( first , std::min( first + MarginBlock , f_N ) );

 f_ord_valid = true;

 }  // end( BinaryKnapsackSolver::build_efficiency_order )

/*--------------------------------------------------------------------------*/

double BinaryKnapsackSolver::max_margin( double rho , Index g ) const
{
 const auto b = v_env_beg[ g ];
 if( b == v_env_beg[ g + 1 ] )
  return( 0 );

 // the line of the envelope at rho is the first one whose right breakpoint
 // is not on the left of rho
 const auto xb = v_env_x.begin() + v_env_xbeg[ g ];
 const auto xe = v_env_x.begin() + v_env_xbeg[ g + 1 ];
 const auto k = b + ( std::lower_bound( xb , xe , rho ) - xb );
 return( v_env_a[ k ] + v_env_m[ k ] * rho );

 }  // end( BinaryKnapsackSolver::max_margin )

/*--------------------------------------------------------------------------*/

double BinaryKnapsackSolver::fractional_relaxation( FracInfo & fi )
{
 // the relaxation makes no difference between integer and continuous items:
 // the greedy fill works on the items entering the relaxation (see n_in) in
 // cached efficiency order, which only has to be (re)computed when profits,
 // weights or the objective sense change (see update_instance() / load()),
 // NOT when the fixings do
 if( ! f_ord_valid )
  build_efficiency_order();

 fi = FracInfo{ -1 , 1 , false , false , 0 , 0 };

 // the part of the fill that the fixings since the last call have left as
 // it was, whose weights grow with the position: the critical item is in
 // it if a prefix sum there exceeds the capacity, and it is the item just
 // before the first such sum
 const auto first = v_fr_w.begin() + 1;
 Index k = Index( std::upper_bound( first , first + f_fr_valid , f_Cd ) -
		  v_fr_w.begin() );
 if( k <= f_fr_valid )
  --k;
 else {  // the fill goes on from where it is right
  double sw = v_fr_w[ f_fr_valid ];
  double sp = v_fr_p[ f_fr_valid ];
  for( k = f_fr_valid ; k < f_N ; ++k ) {
   const int i = v_ord[ k ];
   if( n_in[ i ] ) {  // not fixed nor trivial
    if( sw + n_w[ i ] > f_Cd )
     break;  // the critical item
    sw += n_w[ i ];
    sp += n_p[ i ];
    }
   v_fr_w[ k + 1 ] = sw;
   v_fr_p[ k + 1 ] = sp;
   }
  f_fr_valid = k;
  }

 f_fr_crit = k;
 if( k == f_N ) {  // every item fits
  f_fr_y = 1;
  return( f_base + v_fr_p[ k ] );
  }

 const int i = v_ord[ k ];
 const double y = ( f_Cd - v_fr_w[ k ] ) / n_w[ i ];
 f_fr_y = y;
 fi = FracInfo{ i ,          n_comp[ i ] ? 1 - y : y ,
		! v_I[ i ] , ( bool )n_comp[ i ] ,
		n_p[ i ] ,   y };
 return( f_base + v_fr_p[ k ] + y * n_p[ i ] );

 }  // end( BinaryKnapsackSolver::fractional_relaxation )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackSolver::fractional_x( void )
{
 for( Index k = 0 ; k < f_N ; ++k ) {
  const int i = v_ord[ k ];
  if( n_in[ i ] )  // in the relaxation (not fixed nor trivial)
   f_x[ i ] = fractional_x( i );
  }

 }  // end( BinaryKnapsackSolver::fractional_x )

/*--------------------------------------------------------------------------*/

double BinaryKnapsackSolver::pool_value( const std::vector< double > & x )
 const
{
 if( x.size() != f_N )
  return( - Inf< double >() );

 double v = 0 , w = 0;
 for( Index i = 0 ; i < f_N ; ++i ) {
  const double xi = x[ i ];
  if( ( xi != 0 ) && ( xi != 1 ) )
   return( - Inf< double >() );
  if( v_fxd[ i ] && ( xi != double( v_fxd[ i ] - 1 ) ) )
   return( - Inf< double >() );
  if( xi == 1 ) {
   v += v_P[ i ];
   w += v_W[ i ];
   }
  }

 if( w > f_Cap + 1e-9 * std::max( 1.0 , std::abs( f_Cap ) ) )
  return( - Inf< double >() );
 return( f_sense ? v : - v );

 }  // end( BinaryKnapsackSolver::pool_value )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackSolver::pool_restart( void )
{
 v_pool_prev.clear();
 if( f_max_sol > 1 )
  for( auto & x : v_pool ) {
   const double v = pool_value( x );
   if( v > - Inf< double >() )
    v_pool_prev.emplace_back( v , std::move( x ) );
   }

 v_pool.clear();
 v_pool_val.clear();
 f_pool_cur = 0;

 }  // end( BinaryKnapsackSolver::pool_restart )

/*--------------------------------------------------------------------------*/

double BinaryKnapsackSolver::pool_build(
          std::vector< std::pair< double , std::vector< double > > > & cand ,
          double best )
{
 v_pool.assign( 1 , f_x );
 v_pool_val.assign( 1 , best );
 f_pool_cur = 0;

 // a candidate better than f_x, which only an inexact solve leaves, comes
 // first: all are then sorted, f_x included
 const double tol = 1e-9 * std::max( 1.0 , std::abs( best ) );
 bool better = false;
 for( const auto & c : cand )
  if( c.first > best + tol )
   better = true;
 if( better ) {
  cand.emplace_back( best , f_x );
  v_pool.clear();
  v_pool_val.clear();
  }

 std::stable_sort( cand.begin() , cand.end() ,
                   []( const auto & a , const auto & b ) {
                    return( a.first > b.first );
                    } );

 for( auto & c : cand ) {
  if( v_pool.size() >= std::size_t( f_max_sol ) )
   break;
  if( c.first == - Inf< double >() )
   continue;
  if( std::find( v_pool.begin() , v_pool.end() , c.second ) != v_pool.end() )
   continue;
  v_pool.push_back( std::move( c.second ) );
  v_pool_val.push_back( c.first );
  }

 cand.clear();
 if( ! better )
  return( best );
 f_x = v_pool.front();
 return( v_pool_val.front() );

 }  // end( BinaryKnapsackSolver::pool_build )

/*--------------------------------------------------------------------------*/
/*--------------------------- PRIVATE METHODS ------------------------------*/
/*--------------------------------------------------------------------------*/

void BinaryKnapsackSolver::drop_fixing_queue( void )
{
 for( const Index i : v_fix_queue )
  v_fix_queued[ i ] = 0;
 v_fix_queue.clear();
 v_fix_queued.resize( f_N , 0 );
 v_fxd_in = v_fxd;

 }  // end( BinaryKnapsackSolver::drop_fixing_queue )

/*--------------------------------------------------------------------------*/

void BinaryKnapsackSolver::load( void )
{
 f_ord_valid = false;
 f_norm_valid = false;
 v_fix_queue.clear();
 v_fix_queued.clear();
 v_pool.clear();               // the solutions are of another instance
 v_pool_val.clear();
 v_pool_prev.clear();
 f_pool_cur = 0;

 if( ! f_Block ) {
  f_N = 0;
  f_Cap = 0;
  v_P.clear();
  v_W.clear();
  v_I.clear();
  v_fxd.clear();
  return;
  }

 auto BKB = dynamic_cast< BinaryKnapsackBlock * >( f_Block );
 if( ! BKB )
  throw( std::invalid_argument( "BinaryKnapsackSolver::load: Block must be "
                                "a BinaryKnapsackBlock" ) );

 // (try to) lock the BinaryKnapsackBlock
 bool owned = BKB->is_owned_by( f_id );
 if( ( ! owned ) && ( ! BKB->read_lock() ) )
  throw( std::runtime_error( "BinaryKnapsackSolver::load: unable to lock "
                             "the Block" ) );

 f_sense = ( BKB->get_objective_sense() == Objective::eMax );
 f_N = BKB->get_NItems();
 f_Cap = BKB->get_Capacity();

 const auto & P = BKB->get_Profits();
 const auto & W = BKB->get_Weights();
 const auto & I = BKB->get_Integrality();
 const auto & FXD = BKB->get_fxd();

 v_P.assign( P.begin() , P.end() );
 v_W.assign( W.begin() , W.end() );
 v_I.assign( I.begin() , I.end() );
 v_fxd.assign( FXD.begin() , FXD.end() );

 if( ! owned )
  BKB->read_unlock();

 }  // end( BinaryKnapsackSolver::load )

/*--------------------------------------------------------------------------*/
/*------------------ End File BinaryKnapsackSolver.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
