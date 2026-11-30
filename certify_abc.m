%addpath ../../Intlab_XXXXX/ %select a path where the Intlab package is 

% the rigorous certification requires INTLAB

startintlab

% Test the verifier on your installation.
certify_abc_intlab('selftest');

% Certify the candidate endpoints.
cert = certify_abc_intlab(mesh, sl, su, l_vec, u_vec);
assert(cert.certified, 'The candidate bracket was not certified.');

% Display the enclosure using INTLAB's rigorous output.
infsup(cert.dimension);

save('abc_certificate.mat', ...
     'cert', 'mesh', 'sl', 'su', 'l_vec', 'u_vec');