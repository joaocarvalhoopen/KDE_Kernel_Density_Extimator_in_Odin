package kde_kernel_density_extimator

import "core:fmt"
import "core:math"
import "core:math/rand"
import "core:os"
import "core:slice"

// The model struct that holds the fitted data.

Kernel_density_model :: struct {

    data      : [ ]f64,
    n_samples : int,
    n_dims    : int,
    bandwidth : f64,
}

// Generate a N( 0, 1 ) random number.
gaussian_rand :: #force_inline proc ( ) -> f64 {
    
    // mean  : f64 = 0.0
    // stdev : f64 = 1.0
    return #force_inline rand.float64_normal( 0, 1 )
}

// "Fits" the Kernel Density model to the N-dimensional data.
kde_fit :: proc ( data      : [ ]f64,
                  n_samples : int,
                  n_dims    : int,
                  bandwidth : f64 ) ->
                  ^Kernel_density_model {
    
    model : ^Kernel_density_model = new( Kernel_density_model )
    if model == nil {
       
        fmt.println( "ERROR : in kde_fit( ), while allocating memory for the model." )
        os.exit( -1 )
    }
    
    total_elements : int = n_samples * n_dims
    model.data = make( [ ]f64, total_elements )
    if model.data == nil {
        
        free( model )
        fmt.println( "ERROR : in kde_fit( ), while allocating memory for the model.data slice." )
        os.exit( -1 )
    }
    copy_slice( model.data, data[ : total_elements ] )
    model.n_samples = n_samples
    model.n_dims    = n_dims
    model.bandwidth = bandwidth
    return model
}

// Frees all memory associated with the model.
kde_free :: proc ( model : ^Kernel_density_model ) {

    if model != nil {

        delete( model.data ) 
        free( model )       
    }
}

// Generates new N-dimensional samples from the fitted model.
kde_sample :: proc ( model                 : ^Kernel_density_model,
                     n_samples_to_generate : int ) ->
                     [ ]f64 {
    
    if model == nil || model.data == nil {
   
        return nil
    }
    
    n_dims : int = model.n_dims
    total_new_elements : int = n_samples_to_generate * n_dims
    new_samples : [ ]f64  = make( [ ]f64, total_new_elements )
    if new_samples == nil {
   
        return nil
    }

    for i in 0 ..< n_samples_to_generate {
        
        center_index            : int = int( rand.int63( ) ) % model.n_samples
        center_start_offset     : int = center_index * n_dims
        new_sample_start_offset : int = i * n_dims
        for j in 0 ..< n_dims {
            
            center_dim_j : f64 = model.data[ center_start_offset + j ]
            noise_dim_j  : f64 = gaussian_rand( ) * model.bandwidth
            new_samples[ new_sample_start_offset + j ] = center_dim_j + noise_dim_j
        }
    }
    
    return new_samples
}

//
// Cross validation to find the most correct value for the bandwith.
//

// Calculates the PDF value for a single point (the "left-out" one).
// This calculates f( x_i ) using all points except x_i.
//
//     leave_out_index - The index ( i ) of the point to "leave out".
//     model           - The full model containing all data points and the h to test.
//     
//     return - The PDF score ( likelihood ) for the left-out point.
kde_evaluate_pdf_loocv :: proc ( leave_out_index : int,
                                 model           : ^Kernel_density_model ) -> 
                                 f64 {
 
    total_pdf : f64 = 0.0
    n_dims : int = model.n_dims
    bandwidth : f64 = model.bandwidth
    
    // We are summing over ( n - 1 ) points
    n_samples_in_sum : int = model.n_samples - 1
    if n_samples_in_sum <= 0 {
   
        // Cannot estimate from 0 points
        return 0.0
    }

    // Pre-calculate the constant term for the N-D Gaussian PDF
    // 1 / ( ( sqrt( 2 * pi ) * h )^d )
    const_term : f64 = 1.0 / math.pow_f64( math.sqrt_f64( 2.0 * math.PI ) * bandwidth, f64( n_dims ) )
    
    // Get a pointer to the query point's data ( the one left out )
    start_index : int = leave_out_index * n_dims
    query_point : [ ]f64 = model.data[ start_index : start_index + n_dims ]
    
    // Loop through all points in the model to use them as *centers*
    for k in 0 ..< model.n_samples {
        
        // This is the "Leave-One-Out" part:
        // Skip this kernel if it's the point we are evaluating
        if k == leave_out_index {
            
            continue
        }

        // Get a pointer to the center point's data
        start_index_2 := k * n_dims
        center_point : [ ]f64 = model.data[ start_index_2 : start_index_2 + n_dims ]
        
        // Calculate the squared Euclidean distance
        sum_sq_diff : f64 = 0.0
        for j in 0 ..< n_dims {
            
            diff : f64 = query_point[ j ] - center_point[ j ]
            sum_sq_diff += diff * diff
        }
        
        // Calculate the exponent
        exponent : f64 = -sum_sq_diff / ( 2.0 * bandwidth * bandwidth )
        
        // Add this kernel's contribution to the total PDF
        // ( No division by n here, we do it at the end )
        total_pdf += const_term * math.exp( exponent )
    }
    
    // Return the average PDF from the ( n - 1 ) other points
    return total_pdf / f64( n_samples_in_sum )
}


// Finds the best bandwidth ( h ) using Leave-One-Out Cross-Validation.
//    data           - The raw data array.
//    n_samples      - The number of samples.
//    n_dims         - The number of dimensions.
//    bandwidth_grid - An array of h values to test.
//    n_grid_points  - The number of h values in the grid.
//
//    return - The best bandwidth ( h ) from the grid.
kde_find_best_bandwidth_cv :: proc ( data           : [ ]f64,
                                     n_samples      : int,
                                     n_dims         : int, 
                                     bandwidth_grid : [ ]f64,
                                     n_grid_points  : int ) ->
                                     f64 {
    
    best_h    : f64 = bandwidth_grid[ 0 ]
    max_score : f64 = min( f64 )           //  -1.0e300     // Start with a very small log-likelihood

    fmt.printfln( "==> Starting Cross-Validation." )

    // 1. Loop over every bandwidth ( h ) we want to test
    for h_idx in 0 ..< n_grid_points {
        
        current_h : f64 = bandwidth_grid[ h_idx ]
        
        // Create a temporary model fitted with this h
        // This is inefficient, but clean. kde_fit copies the data.
        temp_model : ^Kernel_density_model = kde_fit( data, n_samples, n_dims, current_h )
        if temp_model == nil {
       
            continue
        }

        current_total_log_likelihood : f64 = 0.0
        
        // 2. Start the LOOCV loop: "leave out" each point i
        for i in 0 ..< n_samples {
            
            // Calculate the likelihood of point i using a model without i
            likelihood : f64 = kde_evaluate_pdf_loocv( i, temp_model )
            
            // Add the log-likelihood
            // We use logs because multiplying many small probabilities causes underflow
            
            // Avoid log( 0 )
            if likelihood > 1e-10 {
                
                current_total_log_likelihood += math.log( likelihood, math.E )
            } else {
                
                current_total_log_likelihood -= 100.0     // Penalize 0-likelihood heavily
            }
        }
        
        fmt.printfln( "  Testing h = %.4f ... Score = %.2f",
                      current_h, current_total_log_likelihood )

        // 3. Check if this h is the new best
        if current_total_log_likelihood > max_score {
            
            max_score = current_total_log_likelihood
            best_h = current_h
        }
        
        // 4. Free the temporary model
        kde_free( temp_model )
    }

    fmt.printfln( "==> Cross-Validation Complete.")
    return best_h
}

test__kde_kernel_density_extimator :: proc ( ) {

    // 1. Define our new 15-point, 3-peak, 2D dataset
    original_data : [ ]f64 = [ ]f64 {
        // Peak 1: 5 points near ( -5, -5 )
        -5.1, -5.0,
        -4.9, -5.1,
        -5.0, -4.9,
        -5.2, -5.0,
        -5.0, -5.2,
        // Peak 2: 5 points near ( 5, 5 )
         5.1,  5.0,
         4.9,  5.1,
         5.0,  4.9,
         5.2,  5.0,
         5.0,  5.2,
        // Peak 3: 5 points near ( 0, 5 )
         0.1,  5.0,
        -0.1,  5.1,
         0.0,  4.9,
         0.2,  5.0,
         0.0,  5.2
    }
    n_samples : int = 15
    n_dims    : int = 2

    
    // 2. Print the sample to learn the PDF- Probability Density Function
    fmt.printfln( "\n==> Original Samples to learn the PDF - Probability Density Function." )
    for i in 0 ..< n_samples {
        
        fmt.printf( "sample %d: ( ", i + 1 )
        for j in 0 ..< n_dims {
            
            fmt.printf( "%f", original_data[ i * n_dims + j ] )
            if j < n_dims - 1 {
                
                fmt.printf( ", " )
            }
        }
        fmt.printfln( " )" )
    }
    fmt.printf( "\n\n" )
    
      
    
    
    // 2. Define the grid of bandwidths (h) to test
    bandwidth_grid : [ ]f64 = [ ]f64{ 0.1, 0.2, 0.5, 0.8, 1.0, 1.2, 1.5, 2.0, 3.0 }
    n_grid_points  : int = 9

    // 3. AUTOMATICALLY FIND THE BEST BANDWIDTH
    best_bandwidth : f64 = kde_find_best_bandwidth_cv(
                                original_data, n_samples, n_dims, bandwidth_grid, n_grid_points )

    fmt.printfln( "\n===>Fitting N-Dimensional KDE Model." )
    fmt.printfln( "Original data points: %d", n_samples )
    fmt.printfln( "Dimensions: %d", n_dims )
    fmt.printfln( "Best Bandwidth ( from CV ): %f", best_bandwidth )     // Print the best h

    // 4. "Fit" the FINAL model using the best bandwidth
    model : ^Kernel_density_model = kde_fit( original_data, n_samples, n_dims, best_bandwidth )
    if model == nil {
        
        fmt.printfln( "ERROR : in test__kde_kernel_density_extimator( ), while fitting the PDF model ( learning the PDF )." )
        os.exit( -1 )
    }
    fmt.printfln( "Model fitted successfully.\n" )
 
    // 5. "Sample" from the model
    n_new_samples : int = 20
    fmt.printfln( "==> Generating %d New %d-D Samples", n_new_samples, n_dims )
    new_samples : [ ]f64 = kde_sample( model, n_new_samples )
    
    if new_samples == nil {
        
        kde_free( model )
        fmt.printfln( "ERROR : in test__kde_kernel_density_extimator( ), while sampling the PDF - Probability Density Function model, generating the sampolkes." )
        os.exit( -1 )
    }

    // 6. Print the new samples
    for i in 0 ..< n_new_samples {
        
        fmt.printf( "Sample %d: ( ", i + 1 )
        for j in 0 ..< n_dims {
            
            fmt.printf( "%f", new_samples[ i * n_dims + j ] )
            if j < n_dims - 1 {
                
                fmt.printf( ", " )
            }
        }
        fmt.printfln( " )" )
    }
    fmt.printf( "\n" )

    // 7. Clean up
    kde_free( model )      
    delete( new_samples )
}
