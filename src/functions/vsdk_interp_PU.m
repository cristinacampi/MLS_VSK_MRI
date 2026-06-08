%-------------------------------------------------------------------------%
%
% File:     vsdk_interp_PU(epoints,dsites,f,rbf,scale)
%
% Goal:     Interpolate the function via VSDK and present the results
%
% Inputs:   epoints:  array of evaluation points
%           dsites:   array of data points used as RBF centers
%           f:        function to be interpolated
%           rbf:      RBF considered in the interpolation
%           scale:    discontinuous scale function
%
% Outputs:  fvsdk:    the interpolant computed at the evaluation points
%           sv:  the singular values of the interpolation matrix
%
% Calls on: DistanceMatrix
%
%
%
% Authors:  S. De Marchi, F. Marchetti, E. Perracchione,
%           Universita' di Padova,
%           Dipartimento di Matematica "Tullio Levi-Civita".
%
% Last modified: 05/07/2018
%
%-------------------------------------------------------------------------%

function [fvsdk] = vsdk_interp_PU(vsk,epoints,dsites,f,rbf,scale,scale_ds,M,npu,ep)
wf = @(e,r) r.^4.*(5*spones(r)-4*r);
% wf = @(ep,r) (max(1-(ep*r),0).^4).* ...
%      (4*(ep*r)+1);        
puctrs = MakeSDGrid(M,npu);
puradius = (sqrt(2))./npu;  % Define the initial PU radius
wep = 1./puradius;  % Parameter for weight function
npu_M = size(puctrs,1);

rhs = reshape(f,[],1);

scale_dsites =  reshape(scale_ds,[],1);
scale_epoints = reshape(scale,[],1);

%in order not to use the scale function, multiply these by 0
scale_dsites = vsk*(scale_dsites-min(scale_dsites(:))) ./ (max(scale_dsites(:))-min(scale_dsites(:)));  
scale_epoints = vsk*(scale_epoints-min(scale_epoints(:))) ./ (max(scale_epoints(:))-min(scale_epoints(:)));  

% New epoints and dsites with added coordinate for VSDK interpolation
dsites_vsdk = [dsites scale_dsites];
epoints_vsdk = [epoints scale_epoints];

neval_M = size(epoints_vsdk,1); % Initialize;
Pf = zeros(neval_M,1);  % Initialize
rbfctrs = dsites_vsdk; % Define the RBF centres

% Compute Shepard evaluation matrix
%DM_eval = DistanceMatrix(epoints,puctrs);
DM_eval = DistanceMatrixCSRBF(epoints,puctrs,wep,M);
SEM = wf(wep,DM_eval);
SEM = spdiags(1./(SEM*ones(npu_M,1)),0,neval_M,neval_M)*SEM;
% Parameter for integer-based partitioning structure
q = ceil(1./puradius);
% Build the partitioning structure for data sites and evaluation points
idx_ds = IntegerBased_MD_Structure(dsites,q,puradius,M);
idx_ep = IntegerBased_MD_Structure(epoints,q,puradius,M);
for j = 1:npu_M
    index1 = IntegerBased_MD_ContainingQuery(puctrs(j,:),q,puradius,M);
    % Find data sites located in the j-th subdomain
    [dxx dx] = IntegerBased_MD_Neighbourhood(dsites,idx_ds,index1,q,M,1);
    idx = IntegerBased_MD_RangeSearch(puctrs(j,:),puradius,dxx,dx);
    [edxx edx] = IntegerBased_MD_Neighbourhood(epoints,idx_ep,index1,q,...
        M,1);
    % Compute the distance matrix
    DM_data = DistanceMatrix(dsites_vsdk(idx,:),rbfctrs(idx,:));
    % Compute the interpolation matrix
    IM = rbf(ep,DM_data);
    % Find the evaluation points located in the j-th subdomain
    eidx = IntegerBased_MD_RangeSearch(puctrs(j,:),puradius,edxx,edx);
    if  (~isempty(eidx)) && (~isempty(idx))
        % Compute local evaluation matrix and the local RBF interpolant
        DM_eval = DistanceMatrix(epoints_vsdk(eidx,:),rbfctrs(idx,:));
        EM = rbf(ep,DM_eval); localfit = EM * (IM\rhs(idx)); %localfit = EM*pcg(IM,rhs(idx),10^(-5),200); 
        % Accumulate global fit

        Pf(eidx) = Pf(eidx) + (localfit.*SEM(eidx,j));
    end
end
fvsdk = Pf;

