all:
	odin build . -out:kde_kernel_density_extimator.exe -o:speed 

clean:
	rm -f kde_kernel_density_extimator.exe

run:
	./kde_kernel_density_extimator.exe
