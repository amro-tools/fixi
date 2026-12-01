#pragma once
#include <Eigen/QR>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fixi/defines.hpp>
#include <limits>
#include <stdexcept>
#include <vector>

namespace Fixi
{
inline Matrix3 diagonal_cell( const Vector3 & cell_lengths )
{
    if( !cell_lengths.allFinite() || ( cell_lengths.array() <= 0.0 ).any() )
    {
        throw std::invalid_argument( "Cell lengths must be finite and positive." );
    }

    Matrix3 cell = Matrix3::Zero();
    cell.diagonal() = cell_lengths.transpose();
    return cell;
}

/** Return the shortest periodic image of a Cartesian row vector.
 *
 * ASE stores cell vectors as rows.  Finding the MIC in a skewed cell is a
 * closest-vector problem; independently rounding fractional coordinates is
 * not sufficient.  Since there are at most three periodic directions, a
 * small exact sphere search around a Babai estimate is inexpensive here.
 */
inline Vector3 mic( const Vector3 & dr, const Matrix3 & cell, const std::array<bool, 3> & pbc )
{
    if( !dr.allFinite() || !cell.allFinite() )
    {
        throw std::invalid_argument( "Displacements and cell vectors must be finite." );
    }

    int n_periodic = 0;
    for( const bool periodic : pbc )
    {
        n_periodic += periodic ? 1 : 0;
    }
    if( n_periodic == 0 )
    {
        return dr;
    }

    Eigen::Matrix<double, 3, Eigen::Dynamic> lattice( 3, n_periodic );
    int column = 0;
    for( int direction = 0; direction < 3; ++direction )
    {
        if( pbc[direction] )
        {
            lattice.col( column++ ) = cell.row( direction ).transpose();
        }
    }

    Eigen::HouseholderQR<Eigen::Matrix<double, 3, Eigen::Dynamic>> qr( lattice );
    const Eigen::MatrixXd qr_matrix = qr.matrixQR();
    const Eigen::MatrixXd upper
        = qr_matrix.topLeftCorner( n_periodic, n_periodic ).template triangularView<Eigen::Upper>();
    const Eigen::VectorXd projected
        = ( qr.householderQ().adjoint() * dr.transpose() ).head( n_periodic );

    const double scale = lattice.colwise().norm().maxCoeff();
    const double singular_threshold = std::numeric_limits<double>::epsilon() * std::max( 1.0, scale ) * 32.0;
    for( int i = 0; i < n_periodic; ++i )
    {
        if( std::abs( upper( i, i ) ) <= singular_threshold )
        {
            throw std::invalid_argument( "Periodic cell vectors must be linearly independent." );
        }
    }

    // Babai nearest-plane point supplies a finite initial search radius.
    Eigen::VectorXd best_shift = Eigen::VectorXd::Zero( n_periodic );
    for( int i = n_periodic - 1; i >= 0; --i )
    {
        double rhs = projected[i];
        for( int j = i + 1; j < n_periodic; ++j )
        {
            rhs -= upper( i, j ) * best_shift[j];
        }
        best_shift[i] = std::round( rhs / upper( i, i ) );
    }
    double best_distance2 = ( projected - upper * best_shift ).squaredNorm();

    Eigen::VectorXd trial_shift = best_shift;
    auto search = [&]( auto && self, int i, double partial_distance2 ) -> void {
        if( i < 0 )
        {
            if( partial_distance2 < best_distance2 )
            {
                best_distance2 = partial_distance2;
                best_shift     = trial_shift;
            }
            return;
        }

        double rhs = projected[i];
        for( int j = i + 1; j < n_periodic; ++j )
        {
            rhs -= upper( i, j ) * trial_shift[j];
        }
        const double center    = rhs / upper( i, i );
        const double remaining = std::max( 0.0, best_distance2 - partial_distance2 );
        const double radius    = std::sqrt( remaining ) / std::abs( upper( i, i ) );
        const auto first       = static_cast<std::int64_t>( std::ceil( center - radius ) );
        const auto last        = static_cast<std::int64_t>( std::floor( center + radius ) );

        for( std::int64_t value = first; value <= last; ++value )
        {
            trial_shift[i]     = static_cast<double>( value );
            const double error = rhs - upper( i, i ) * trial_shift[i];
            self( self, i - 1, partial_distance2 + error * error );
        }
    };
    search( search, n_periodic - 1, 0.0 );

    return ( dr.transpose() - lattice * best_shift ).transpose();
}

inline Vector3 mic( const Vector3 & dr, const Vector3 & cell_lengths, const std::array<bool, 3> & pbc )
{
    return mic( dr, diagonal_cell( cell_lengths ), pbc );
}

inline std::array<double, 2> check_constraints(
    const std::vector<FixedBondLengthPair> & pairs, const Eigen::Ref<Vectorfield> positions,
    const Eigen::Ref<Vectorfield> velocities, const Matrix3 & cell, const std::array<bool, 3> & pbc )
{
    if( positions.rows() != velocities.rows() )
    {
        throw std::invalid_argument( "Positions and velocities must contain the same number of atoms." );
    }

    double max_position_correction = {};
    double max_velocity_correction = {};

    const int n_pairs = pairs.size();
    for( int idx_pair = 0; idx_pair < n_pairs; idx_pair++ )
    {
        const int i      = pairs[idx_pair].i;
        const int j      = pairs[idx_pair].j;
        const double dij = pairs[idx_pair].dij; // desired constrained bond length
        if( i < 0 || j < 0 || i >= positions.rows() || j >= positions.rows() )
        {
            throw std::out_of_range( "Constraint atom index is outside the supplied arrays." );
        }

        const Vector3 s   = mic( positions.row( i ) - positions.row( j ), cell, pbc );
        const double s2   = s.squaredNorm();
        const double dij2 = dij * dij;

        // Report the same dimensionless correction multiplier that
        // Rattle::adjust_positions and ASE use for their convergence test.
        const double position_correction
            = s2 == 0.0 ? std::numeric_limits<double>::infinity() : std::abs( 0.5 * ( dij2 - s2 ) / s2 );
        max_position_correction = std::max( max_position_correction, position_correction );

        const Vector3 vij  = velocities.row( i ) - velocities.row( j );
        const double velocity_correction = std::abs( s.dot( vij ) / dij2 );
        max_velocity_correction           = std::max( max_velocity_correction, velocity_correction );
    }

    return { max_position_correction, max_velocity_correction };
}

inline std::array<double, 2> check_constraints(
    const std::vector<FixedBondLengthPair> & pairs, const Eigen::Ref<Vectorfield> positions,
    const Eigen::Ref<Vectorfield> velocities, const Vector3 & cell_lengths, const std::array<bool, 3> & pbc )
{
    return check_constraints( pairs, positions, velocities, diagonal_cell( cell_lengths ), pbc );
}
} // namespace Fixi
