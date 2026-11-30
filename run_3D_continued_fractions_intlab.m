%% 3D continued fractions using the supplied tetrahedral ball mesher.
% Initialize INTLAB with startintlab before running. Certification is true
% ONLY when out.cert.certified is true. 'five' is the paper's finite example.
certified=false; cert=struct('certified',false);
out=struct('certified',false,'cert',cert); % invalidate previous workspace flags
options=struct;
%options.SystemMode='five';  % 'five' or 'lattice'
options.SystemMode='lattice';  % 'five' or 'lattice'
N = 100;
options.Hcap=1/N;         % actual tetrahedron diameter cap, not nominal spacing
options.R=40;              % integer lattice cutoff: retain |e|<R+2
options.TailStrategy='cutoff';
options.UseParallel=true;
options.MaxWorkers=10;
options.GeometryCacheMB=128; % per copy, with additional worker/working storage
options.Certify=true;
out=cf3d_dimension(options);
cert=out.cert; certified=out.certified; sl=out.sl; su=out.su;
