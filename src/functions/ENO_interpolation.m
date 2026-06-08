%%
% Vorrei far vedere che usando VSDK si migliora il contrasto, usare
% funzione ssim di Matlab modificata

%% marmoset

function metrics_ENO = ENO_interpolation(f_downsampled, f_orig, th_metrics, images, folder_reconstruction, folder_error)

% Rescaling

% mmm = max(max(abs(f)));
% f_aux = f_aux./mmm;
% f = f./mmm;

% n = 5;
% lambda = 0;
% delta = 88;
% nn = n;

% No Rescaling

n = 4;
% Numero di nearest neighbors del punto di valutazione per valutare se ci
% sono salti e poi ricostruire la funzione

lambda = 0;
% È un parametro di regolarizzazione alla Tikhonov

delta = 0; %5e-3; %12e4; 
% Senza riscalare, 12e4 è la soglia per cui di fatto non si usano VSDK ma
% interpolazione RBF locale. La variabile counter conta quanti punti di
% valutazione sono stati ricostruiti utilizzando VSDK.

nn = n;     
% Numero di nodi tra gli n più vicini al punto di valutazione da utilizzare
% per assegnare la classe per VSDK al punto di valutazione



%%%%%%%%%%%%% CHOOSE THE DATA SITES AND EPOINTS %%%%%%%%%%%%%%%%%%%%%%%%%%%%%

[xx,yy] = meshgrid(linspace(-1,1,size(f_downsampled,2)),linspace(-1,1,size(f_downsampled,1)));
dsites = [xx(:) yy(:)];

[X,Y] = meshgrid(linspace(-1,1,size(f_orig,2)),linspace(-1,1,size(f_orig,1)));
epoints = [X(:) Y(:)];

%%%%%%%%%%%%% SET THE FUNCTION %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

rhs = reshape(f_downsampled,size(dsites,1),1);                   
testfunction = f_orig;
testfunction_srotola = reshape(f_orig,size(epoints,1),1);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% rbf = @(e,r) exp(-(e*r).^2);    % RBF choice

rbf = @(e,r) exp(-e*r);

% rbf =@(e,r) exp(-e*r).*(15+15*e*r+6*(e*r).^2+(e*r).^3) ; %Matern c6

% rbf = @(e,r) max(0,1-e.*r).^8.*(32.*(e.*r).^3 + 25.*(e.*r).^2 + 8.*(e.*r)+1); %Wendland c6

% rbf = @(e,r) max(0,1-e.*r).^4.*(4.*(e.*r) + 1); %Wendland c2

mine = 0.001; maxe = 1e2; ne = 300;
ep_vec = linspace(mine,maxe,ne);

%% ENO

tempo_eno_2 = tic;

[idxs,D] = knnsearch(dsites,epoints,'K',n);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

rbf_interp_srotola = zeros(size(epoints,1),1);

counter = 0;

for i=1:size(epoints,1)

    current_epoint = epoints(i,:);
    current_neighbors = dsites(idxs(i,:),:);
    current_fvalues = rhs(idxs(i,:));
    current_distances = D(i,:);
    [~,index_closest] = min(current_distances);


    % Compute distances among neighbors

    DD = DistanceMatrix(current_neighbors,current_neighbors);
    F = DistanceMatrix(current_fvalues,current_fvalues);

    derivative_matrix = (F  + eye(n))./(DD + 1e-8 + eye(n)) - eye(n);
    
    maximum_derivative(i) = max(max(derivative_matrix));

    if maximum_derivative(i) > delta

        counter = counter + 1;

        current_neighbors_classes = kmeans(current_fvalues,2);
        current_neighbors_aug = [current_neighbors current_neighbors_classes];

        mdl = fitcknn(current_neighbors,current_neighbors_classes,'NumNeighbors',nn,'Distance','euclidean');
%         mdl = fitcsvm(current_neighbors,current_neighbors_classes);

        current_epoint_aug = [current_epoint predict(mdl,current_epoint)];

  
        [ep_best,~,~] = cv_rippa_ext(current_neighbors_aug,current_fvalues,rbf,ep_vec,n,'inf');
        DM_data = DistanceMatrix(current_neighbors_aug,current_neighbors_aug); 

        IM = rbf(ep_best,DM_data);

        DM_eval = DistanceMatrix(current_epoint_aug,current_neighbors_aug);
        
        EM = rbf(ep_best,DM_eval);
        coeffs = ((IM+lambda*eye(size(IM)))\(current_fvalues));
        rbf_interp_srotola(i) = EM*coeffs;        
    
    else
        
        [ep_best,~,~] = cv_rippa_ext(current_neighbors,current_fvalues,rbf,ep_vec,n,'inf');
        IM = rbf(ep_best,DD);        
        EM = rbf(ep_best,current_distances);

        coeffs = ((IM+lambda*eye(size(IM)))\(current_fvalues));
        rbf_interp_srotola(i) = EM*coeffs;   

    end

%     disp(i)

end

rbf_interp = reshape(rbf_interp_srotola,size(X,1),size(X,2));

tempo_eno_2 = toc(tempo_eno_2);

maxerr = norm(rbf_interp_srotola-testfunction_srotola,inf);
rms_err = sqrt(mean((rbf_interp_srotola-testfunction_srotola).^2));

metrics_ENO = useful_metrics(f_orig,th_metrics,rbf_interp);
% metrics = {mean_abs_diff, mean_frob, mean_rel_diff, similarity_index, contrast_index, lum_index, struct_index, peaksnr};

% fprintf('Infinity norm error RBF-ENO: %e\n\n',maxerr)
% fprintf('RMSE RBF-ENO: %e\n\n',rms_err)
% fprintf('SSIM RBF-ENO: %f\n\n',metrics{4})
% fprintf('MAE RBF-ENO: %f\n\n',metrics{1});
% fprintf('MRE RBF-ENO: %f\n\n',metrics{3});
% fprintf('MFN RBF-ENO: %f\n\n',metrics{2});
% fprintf('MCI RBF-ENO: %f\n\n',metrics{5});
% fprintf('MLI RBF-ENO: %f\n\n',metrics{6});
% fprintf('MSI RBF-ENO: %f\n\n',metrics{7});
% fprintf('Time RBF-ENO: %f\n\n',tempo_eno_2)

if images
    plot_reconstruction(rbf_interp, 'RBF-ENO reconstruction',folder_reconstruction)
    plot_error(f_orig, rbf_interp, 'diff orig e ENO', 'diff relativa orig e ENO',folder_error)
end
% figure
% imagesc(rbf_interp)
% title('RBF-ENO reconstruction')
% 
% figure
% imagesc(f_aux)
% title('Original function')
% 
% figure
% imagesc(f)
% title('Downsampled function')

end