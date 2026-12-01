#pragma once
#include <fixi/backend.hpp>
#include <fixi/buckets.hpp>
#include <fixi/defines.hpp>
#include <fixi/utils.hpp>
#include <atomic>
#include <cmath>
#include <limits>
#include <stdexcept>
namespace Fixi
{

class Rattle
{
    const std::vector<FixedBondLengthPair> pairs{};
    const std::vector<std::vector<FixedBondLengthPair>> buckets{};
    int max_atom_index{ -1 };

    std::vector<std::vector<double>> pairwise_hg_ij{};
    std::vector<std::vector<Vector3>> pairwise_constraint_forces{};

    /** Pair virial multiplied by timestep^2. */
    Matrix3 scaled_virial{};

    int iteration{ 0 };

    Matrix3 compute_scaled_virial(
        const Eigen::Ref<Vectorfield> reference_positions, const Matrix3 & cell,
        const std::array<bool, 3> & pbc )
    {
        Matrix3 stress_tensor = Matrix3::Zero();

        // In order not to create any race conditions we iterate over the buckets serially
        for( int idx_bucket = 0; idx_bucket < buckets.size(); idx_bucket++ )
        {
            const auto & bucket = buckets[idx_bucket];

            auto cb = [&]( int idx_pair ) {
                const auto pair = bucket[idx_pair];
                const int i     = pair.i;
                const int j     = pair.j;

                const Vector3 rij
                    = mic( reference_positions.row( i ) - reference_positions.row( j ), cell, pbc );
                const double hg   = pairwise_hg_ij[idx_bucket][idx_pair];

                // The accumulated position correction for atom i is
                //
                //   delta r_i = -h g r_ij / m_i.
                //
                // In velocity Verlet the displacement caused by a force is
                //
                //   delta r_i = dt^2 F_i / (2 m_i).
                //
                // Consequently cij below is the physical pair constraint force multiplied by dt^2:
                //
                //   cij = F_ij dt^2 = -2 h g r_ij.
                const Vector3 cij = -2.0 * hg * rij;

                // Save the pairwise constraint forces
                pairwise_constraint_forces[idx_bucket][idx_pair] = cij;

                // This is a pair virial multiplied by dt^2.
                const Matrix3 stress_tensor_ij = rij.transpose() * cij;
                return stress_tensor_ij;
            };

            auto red = [&]( auto & lhs, const auto & rhs ) { lhs += rhs; };

            stress_tensor += Backend::transform_reduce<Matrix3>( bucket.size(), cb, red, Matrix3::Zero() );
        }
        return stress_tensor;
    }

    void validate_configuration() const
    {
        validate_solver_parameters();

        // The constrained-pair topology is immutable, so these checks only need to run when
        // the Rattle object is constructed.  Repeating them for every MD step would add a
        // serial O(number of constraints) prefix to otherwise parallel work.
        for( const auto & pair : pairs )
        {
            if( pair.i == pair.j )
            {
                throw std::runtime_error( "Pairs are not valid. There is at least one pair (i,j) with i==j." );
            }
            if( pair.i < 0 || pair.j < 0 )
            {
                throw std::invalid_argument( "Constraint atom indices must be non-negative." );
            }
            if( !std::isfinite( pair.dij ) || pair.dij <= 0.0 )
            {
                throw std::invalid_argument( "Constrained bond lengths must be finite and positive." );
            }
        }
    }

    void validate_solver_parameters() const
    {
        if( maxiter <= 0 )
        {
            throw std::invalid_argument( "maxiter must be positive." );
        }
        if( !std::isfinite( tolerance ) || tolerance < 0.0 )
        {
            throw std::invalid_argument( "tolerance must be finite and non-negative." );
        }
    }

    void validate_state_shapes(
        const Eigen::Ref<Vectorfield> reference_positions, const Eigen::Ref<Vectorfield> adjusted_values,
        const Eigen::Ref<Scalarfield> masses ) const
    {
        if( reference_positions.rows() != adjusted_values.rows() || reference_positions.rows() != masses.rows() )
        {
            throw std::invalid_argument( "Positions, adjusted values, and masses must contain the same number of atoms." );
        }
        if( reference_positions.cols() != 3 || adjusted_values.cols() != 3 )
        {
            throw std::invalid_argument( "Position and velocity arrays must have shape (n_atoms, 3)." );
        }

        // Pair indices are immutable and were validated by the constructor.  Keeping the
        // largest one lets the hot adjustment path validate array bounds in constant time
        // instead of scanning every constraint before doing the parallel work.
        if( max_atom_index >= reference_positions.rows() )
        {
            throw std::out_of_range( "Constraint atom index is outside the supplied arrays." );
        }
    }

public:
    int maxiter{};
    double tolerance{};

    Rattle( int maxiter, double tolerance, const std::vector<FixedBondLengthPair> & pairs )
            : pairs( pairs ), buckets( bucket_sorter( pairs ) ), maxiter( maxiter ), tolerance( tolerance )
    {
        validate_configuration();

        for( const auto & pair : pairs )
        {
            max_atom_index = std::max( max_atom_index, std::max( pair.i, pair.j ) );
        }

        pairwise_hg_ij.resize( buckets.size() );
        pairwise_constraint_forces.resize( buckets.size() );

        for( int idx_bucket = 0; idx_bucket < buckets.size(); idx_bucket++ )
        {
            pairwise_hg_ij[idx_bucket].resize( buckets[idx_bucket].size() );
            pairwise_constraint_forces[idx_bucket].resize( buckets[idx_bucket].size() );
            for( auto & force : pairwise_constraint_forces[idx_bucket] )
            {
                force.setZero();
            }
        }
    }

    const std::vector<FixedBondLengthPair> & get_pairs() const
    {
        return pairs;
    }

    Vectorfield get_scaled_constraint_forces( int n_atoms ) const
    {
        if( n_atoms < 0 )
        {
            throw std::invalid_argument( "The number of atoms must be non-negative." );
        }
        for( const auto & pair : pairs )
        {
            if( pair.i >= n_atoms || pair.j >= n_atoms )
            {
                throw std::out_of_range( "Constraint atom index is outside the requested force array." );
            }
        }
        Vectorfield forces( n_atoms, 3 );
        forces.setZero();

        for( int idx_bucket = 0; idx_bucket < buckets.size(); idx_bucket++ )
        {
            const auto & bucket = buckets[idx_bucket];

#pragma omp parallel for
            for( int idx_pair = 0; idx_pair < bucket.size(); idx_pair++ )
            {
                const auto & pair   = bucket[idx_pair];
                const int i         = pair.i;
                const int j         = pair.j;
                const Vector3 & cij = pairwise_constraint_forces[idx_bucket][idx_pair];

                forces.row( i ) += cij;
                forces.row( j ) -= cij;
            }
        }
        return forces;
    }

    Vectorfield get_constraint_forces( int n_atoms, double timestep ) const
    {
        if( !std::isfinite( timestep ) || timestep == 0.0 )
        {
            throw std::invalid_argument( "The timestep must be finite and non-zero." );
        }
        return get_scaled_constraint_forces( n_atoms ) / ( timestep * timestep );
    }

    Matrix3 get_scaled_virial() const
    {
        return scaled_virial;
    }

    int get_iteration() const
    {
        return iteration;
    }

    double adjust_positions(
        const Eigen::Ref<Vectorfield> reference_positions, Eigen::Ref<Vectorfield> adjusted_positions,
        const Eigen::Ref<Scalarfield> masses, const Matrix3 & cell, const std::array<bool, 3> & pbc )
    {
        validate_solver_parameters();
        validate_state_shapes( reference_positions, adjusted_positions, masses );
        iteration = 0;
        scaled_virial.setZero();
        std::atomic<bool> invalid_mass{ false };

        for( int current_iteration = 0; current_iteration < maxiter; ++current_iteration )
        {
            double correction_max{ 0.0 };
            // In order not to create any race conditions we iterate over the buckets serially
            for( int idx_bucket = 0; idx_bucket < buckets.size(); idx_bucket++ )
            {
                const auto & bucket = buckets[idx_bucket];

                auto cb = [&]( int idx_pair ) {
                    const auto & pair = bucket[idx_pair];

                    // Reset per-pair state as part of the first correction pass.  Keeping the
                    // reset in the same parallel traversal avoids a separate O(number of
                    // constraints) memory pass and a separate OpenMP region on every MD step.
                    if( current_iteration == 0 )
                    {
                        pairwise_hg_ij[idx_bucket][idx_pair] = 0.0;
                        pairwise_constraint_forces[idx_bucket][idx_pair].setZero();
                    }

                    const int i      = pair.i;
                    const int j      = pair.j;
                    const double mi  = masses[i];
                    const double mj  = masses[j];
                    const double dij = pair.dij; // desired constrained bond length

                    // Masses can change between calls, so they cannot be checked by the
                    // constructor.  Check them inside the existing parallel constraint pass
                    // rather than adding a serial O(number of constraints) validation pass.
                    if( !std::isfinite( mi ) || !std::isfinite( mj ) || mi <= 0.0 || mj <= 0.0 )
                    {
                        invalid_mass.store( true, std::memory_order_relaxed );
                        return std::numeric_limits<double>::infinity();
                    }

                    const Vector3 r0  = reference_positions.row( i ) - reference_positions.row( j );
                    const Vector3 d0  = mic( r0, cell, pbc );

                    // `d0` is the minimum-image bond vector in the old constrained geometry.
                    // `d1` is the current approximation to that same periodic image.  Writing d1
                    // this way, instead of applying MIC to the new displacement independently,
                    // prevents the constrained bond from switching images at a cell boundary and
                    // matches ASE's FixBondLengths implementation.
                    const Vector3 d1  = adjusted_positions.row( i ) - adjusted_positions.row( j ) - r0 + d0;
                    const double d1_2 = d1.squaredNorm();
                    const double dij2 = dij * dij;

                    const double denominator = d0.dot( d1 );
                    if( !std::isfinite( denominator ) || denominator == 0.0 )
                    {
                        return std::numeric_limits<double>::infinity();
                    }

                    const double reduced_mass = 1.0 / ( 1.0 / mi + 1.0 / mj );

                    // If the constraint is violated, change adjusted_positions.  This is achieved
                    // by solving
                    //
                    //   | (adjusted_positions[i] + x m d0 / mi)
                    //     - (adjusted_positions[j] - x m d0 / mj) |^2 = dij^2
                    //
                    // for x, where m is the reduced mass.  Neglecting x^2 terms gives
                    //
                    //   x = (dij^2 - |d1|^2) / (2 d0 . d1).
                    //
                    // This is ASE's correction multiplier and therefore also the quantity to
                    // compare with `tolerance`.  In the older h*g notation used for the stored
                    // constraint force, h*g = -x*m.
                    const double x            = 0.5 * ( dij2 - d1_2 ) / denominator;
                    if( !std::isfinite( x ) )
                    {
                        return std::numeric_limits<double>::infinity();
                    }

                    const double abs_x = std::abs( x );
                    if( abs_x > tolerance )
                    {
                        adjusted_positions.row( i ) += x * reduced_mass * d0 / mi;
                        adjusted_positions.row( j ) -= x * reduced_mass * d0 / mj;

                        // hg is defined so that delta r_i = -hg * d0 / mi.
                        pairwise_hg_ij[idx_bucket][idx_pair] -= x * reduced_mass;
                    }

                    return abs_x;
                };

                const double correction_max_bucket = Backend::transform_max( bucket.size(), cb );
                if( invalid_mass.load( std::memory_order_relaxed ) )
                {
                    throw std::invalid_argument( "Constrained atoms must have finite, positive masses." );
                }
                if( !std::isfinite( correction_max_bucket ) )
                {
                    throw std::runtime_error( "Constraint correction is singular or non-finite." );
                }
                correction_max = std::max( correction_max_bucket, correction_max );
            }
            iteration = current_iteration + 1;
            if( correction_max <= tolerance )
            {
                scaled_virial = compute_scaled_virial( reference_positions, cell, pbc );
                return correction_max;
            }
        }

        throw std::runtime_error( "RATTLE position constraints did not converge." );
    }

    double adjust_positions(
        const Eigen::Ref<Vectorfield> reference_positions, Eigen::Ref<Vectorfield> adjusted_positions,
        const Eigen::Ref<Scalarfield> masses, const Vector3 & cell_lengths, const std::array<bool, 3> & pbc )
    {
        return adjust_positions(
            reference_positions, adjusted_positions, masses, diagonal_cell( cell_lengths ), pbc );
    }

    double adjust_velocities(
        const Eigen::Ref<Vectorfield> positions, Eigen::Ref<Vectorfield> adjusted_velocities,
        const Eigen::Ref<Scalarfield> masses, const Matrix3 & cell, const std::array<bool, 3> & pbc )
    {
        validate_solver_parameters();
        validate_state_shapes( positions, adjusted_velocities, masses );
        iteration = 0;
        std::atomic<bool> invalid_mass{ false };
        for( int current_iteration = 0; current_iteration < maxiter; ++current_iteration )
        {
            double correction_max{ 0.0 };

            // In order not to create any race conditions we iterate over the buckets serially
            for( int idx_bucket = 0; idx_bucket < buckets.size(); idx_bucket++ )
            {
                const auto & bucket = buckets[idx_bucket];
                auto cb             = [&]( int idx_pair ) {
                    const auto & pair = bucket[idx_pair];

                    const int i       = pair.i;
                    const int j       = pair.j;
                    const double mi   = masses[i];
                    const double mj   = masses[j];
                    const double dij  = pair.dij; // desired constrained bond length
                    const double dij2 = dij * dij;

                    // As in adjust_positions, fold the mutable-mass validation into the
                    // parallel constraint pass so validation does not serialize the solve.
                    if( !std::isfinite( mi ) || !std::isfinite( mj ) || mi <= 0.0 || mj <= 0.0 )
                    {
                        invalid_mass.store( true, std::memory_order_relaxed );
                        return std::numeric_limits<double>::infinity();
                    }

                    const Vector3 rij = mic( positions.row( i ) - positions.row( j ), cell, pbc );
                    const Vector3 vij = adjusted_velocities.row( i ) - adjusted_velocities.row( j );

                    // The velocity constraint is
                    //
                    //   rij . (vi - vj) = 0.
                    //
                    // Correcting the momenta by +/- x*m*rij, with reduced mass m, and solving
                    // the resulting linear equation gives
                    //
                    //   x = -(rij . vij) / dij^2.
                    //
                    // As for positions, ASE defines convergence in terms of |x| rather than the
                    // unscaled dot-product residual.
                    const double x = -rij.dot( vij ) / dij2;
                    if( !std::isfinite( x ) )
                    {
                        return std::numeric_limits<double>::infinity();
                    }
                    const double abs_x = std::abs( x );
                    if( abs_x > tolerance )
                    {
                        const double reduced_mass = 1.0 / ( 1.0 / mi + 1.0 / mj );
                        adjusted_velocities.row( i ) += x * reduced_mass * rij / mi;
                        adjusted_velocities.row( j ) -= x * reduced_mass * rij / mj;
                    }
                    return abs_x;
                };

                const double correction_max_bucket = Backend::transform_max( bucket.size(), cb );
                if( invalid_mass.load( std::memory_order_relaxed ) )
                {
                    throw std::invalid_argument( "Constrained atoms must have finite, positive masses." );
                }
                if( !std::isfinite( correction_max_bucket ) )
                {
                    throw std::runtime_error( "Velocity constraint correction is non-finite." );
                }
                correction_max = std::max( correction_max_bucket, correction_max );
            }
            iteration = current_iteration + 1;
            if( correction_max <= tolerance )
            {
                return correction_max;
            }
        }

        throw std::runtime_error( "RATTLE velocity constraints did not converge." );
    }

    double adjust_velocities(
        const Eigen::Ref<Vectorfield> positions, Eigen::Ref<Vectorfield> adjusted_velocities,
        const Eigen::Ref<Scalarfield> masses, const Vector3 & cell_lengths, const std::array<bool, 3> & pbc )
    {
        return adjust_velocities( positions, adjusted_velocities, masses, diagonal_cell( cell_lengths ), pbc );
    }
};

} // namespace Fixi
