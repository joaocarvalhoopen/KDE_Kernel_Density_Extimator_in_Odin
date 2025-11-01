package main

import "core:fmt"

import kde "./kde_kernel_density_extimator"

main :: proc ( ) {
    
    fmt.printfln( "Kernel Density Extimator - Extimate the PDF of the samples derivated from a Gaussian smoth model, with with bandwith extimated by cross validation...." )
    
    kde.test__kde_kernel_density_extimator( )
    
    fmt.printfln( "...end of Kernel Density Extimator - Extimate the PDF of the samples derivated from a Gaussian smoth model, with with bandwith extimated by cross validation...." )
}
