function cert=certify_cf3d_saved(filename,opts,tLower,tUpper)
%CERTIFY_CF3D_SAVED Certify frozen 3D data without repeating mesh/root searches.
% startintlab
% cert=certify_cf3d_saved('CF3D_data_five.mat');
% Optional endpoints widen a trial bracket with the same positive vectors.
if nargin<1||isempty(filename),filename='CF3D_data_five.mat';end
if isstring(filename)&&isscalar(filename),filename=char(filename);end
validateattributes(filename,{'char'},{'row','nonempty'});
if nargin<2||isempty(opts),opts=struct;end
D=load(filename,'settings','mesh3D','sl','su','l_vec','u_vec');
required={'settings','mesh3D','sl','su','l_vec','u_vec'};
for j=1:numel(required),assert(isfield(D,required{j}),'Missing saved field %s.',required{j});end
if nargin<3||isempty(tLower),tLower=D.sl;end
if nargin<4||isempty(tUpper),tUpper=D.su;end
cfg=struct('SystemMode',D.settings.SystemMode,'R',D.settings.R,'TailStrategy',D.settings.TailStrategy);
cert=certify_cf3d_intlab(D.mesh3D,tLower,tUpper,D.l_vec,D.u_vec,cfg,opts);certified=cert.certified; %#ok<NASGU>
save(filename,'cert','certified','-append');
[folder,name]=fileparts(filename);inputFile=filename; %#ok<NASGU>
save(fullfile(folder,[name '_certificate.mat']),'cert','cfg','inputFile','tLower','tUpper','-v7.3');
end
