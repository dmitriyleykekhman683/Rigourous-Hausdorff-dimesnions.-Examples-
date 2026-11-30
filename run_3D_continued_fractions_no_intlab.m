%% Floating-point 3D continued-fraction comparison bounds; no INTLAB required.
certified=false; cert=struct('certified',false);
out=struct('certified',false,'cert',cert);
options=struct;
%options.SystemMode='five';  % 'five' or 'lattice'
options.SystemMode='lattice';  % 'five' or 'lattice'
N = 15;
options.Hcap=1/N;
options.R=15;
options.TailStrategy='cutoff';
options.UseParallel=true;
options.MaxWorkers=10;
options.GeometryCacheMB=128;
options.Certify=false;
out=cf3d_dimension(options);
certified=false; sl=out.sl; su=out.su;
