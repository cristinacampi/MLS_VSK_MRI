clc; clear;
close all

% RBF used for VSK-PU and weight function in MLS
rbf_type = 'matern'; % Matern and Gaussian
direction = 'horizontal'; % choose between horizontal and vertical
solver = 'qr'; % Use qr decomposition to solve the normal equation
nomi = {'RMSE','TV', 'SI', 'pSNR'};

if strcmp(rbf_type,'matern')
    % Matern C0 RBF
    rbf = @(e,r) exp(-(e*r));
    % Gaussian RBF
elseif strcmp(rbf_type,'Gaus')
    rbf = @(e,r) exp(-(e*r).^2);
end

ep_list = [1, 50]; % shape parameter values
method = {'nearest','linear'};
degree_list = [1,2,3,4];
regularization = 0; meshStep = 2;

%slice = 30; % the selected slice to be interpolated
adc_001 = niftiread('./ADC.nii');
adc_001 = double(adc_001);

path_res = './res_ADC/';

if strcmp(direction,'vertical')
    nslice = size(adc_001,2)
elseif strcmp(direction,'horizontal')
    nslice = size(adc_001,3);
end


for slice = 1 : nslice
    slice
    clear Pf_MLSVSK Pf_MLS Pf_interp2_linear Pf_interp2_cubic
    if strcmp(direction,'vertical')
        adc_orig = adc_001(:,slice,:,2); [r1,r2,r3] = size(adc_orig);
        adc_orig = reshape(adc_orig, [r1, r3]);
    elseif strcmp(direction,'horizontal')
        adc_orig = adc_001(:,:,slice,2);
    end

    % Zeroing nan, inf and negative values
    adc_orig(isinf(adc_orig)) = 0;
    adc_orig(adc_orig < 0 ) = 0;
    adc_orig(isnan(adc_orig)) = 0;

    [f_adc, X_dsites, Y_dsites ,dsites, X_epoints, Y_epoints, epoints] = ...
        downsample(adc_orig, meshStep);

    Pf_interp2_linear = interp2(X_dsites, Y_dsites, f_adc, X_epoints, Y_epoints, 'linear');
    Pf_interp2_linear(Pf_interp2_linear < 0) = 0;

    Pf_interp2_cubic = interp2(X_dsites, Y_dsites, f_adc, X_epoints, Y_epoints, 'cubic');
    Pf_interp2_cubic(Pf_interp2_cubic < 0) = 0;

    res_interp2_linear(slice,:) = [rmse(adc_orig(:), Pf_interp2_linear(:)), total_variation(Pf_interp2_linear),  sharpness_index(Pf_interp2_linear, 0),psnr(Pf_interp2_linear, adc_orig)];
    res_interp2_cubic(slice,:) = [rmse(adc_orig(:), Pf_interp2_cubic(:)), total_variation(Pf_interp2_cubic),  sharpness_index(Pf_interp2_cubic, 0),psnr(Pf_interp2_cubic, adc_orig)];
end

res_interp2_linear = array2table(res_interp2_linear, 'VariableNames', nomi);
save([path_res,'/res_synth_interp_linear.mat'],"res_interp2_linear","-mat")
writetable(res_interp2_linear, [path_res,'/res_synth_interp_linear.csv']);
res_interp2_cubic = array2table(res_interp2_cubic, 'VariableNames', nomi);
save([path_res,'/res_synth_interp_cubic.mat'],"res_interp2_cubic","-mat")
writetable(res_interp2_cubic, [path_res,'/res_synth_interp_cubic.csv']);

for it_degree = 1 : size(degree_list,2)
    degree = degree_list(it_degree)
    n = 2 * nchoosek(2 + degree, degree);
    for it_ep = 1 : size(ep_list,2)
        ep = ep_list(it_ep)
        clear res_MLS
        for slice = 1 : nslice
            slice
            clear Pf_MLSVSK Pf_MLS Pf_interp2_linear Pf_interp2_cubic
            if strcmp(direction,'vertical')
                adc_orig = adc_001(:,slice,:,2); [r1,r2,r3] = size(adc_orig);
                adc_orig = reshape(adc_orig, [r1, r3]);
            elseif strcmp(direction,'horizontal')
                adc_orig = adc_001(:,:,slice,2);
            end

            % Zeroing nan, inf and negative values
            adc_orig(isinf(adc_orig)) = 0;
            adc_orig(adc_orig < 0 ) = 0;
            adc_orig(isnan(adc_orig)) = 0;

            [f_adc, X_dsites, Y_dsites ,dsites, X_epoints, Y_epoints, epoints] = ...
                downsample(adc_orig, meshStep);
            % *** The stencil selection and the right hand side **
            idx_nearest = num2cell(knnsearch(dsites, epoints, 'K', n),2);
            stencil = cellfun(@(x) dsites(x,:), idx_nearest, 'UniformOutput', 0 );
            rhs = reshape(f_adc,[],1);
            rhs_cell = cellfun(@(x) rhs(x), idx_nearest, 'UniformOutput',false);


            % *** conventional MLS ***
            Pf_MLS = cellfun(@(c1,c2,c3) MLS(c1,c2,c3, rbf, ep, degree, regularization, solver), ...
                num2cell(epoints,2), stencil, rhs_cell);
            Pf_MLS(Pf_MLS < 0 ) = 0;
            Pf_MLS = reshape(Pf_MLS, size(X_epoints));
            res_MLS(slice,:) = [rmse(adc_orig(:), Pf_MLS(:)), total_variation(Pf_MLS),  sharpness_index(Pf_MLS, 0),psnr(Pf_MLS, adc_orig)];

        end
        filename = [path_res,'/res_synth_mls_matern_ep',num2str(ep),'_degree',num2str(degree),'.csv'];
        res_MLS = array2table(res_MLS, 'VariableNames', nomi);
        writetable(res_MLS, filename);
        save([path_res,'/res_synth_mls_matern_ep',num2str(ep),'_degree',num2str(degree),'.mat'],"res_MLS","-mat")

    end
end

for it_degree = 1 : size(degree_list,2)
    degree = degree_list(it_degree)
    n = 2 * nchoosek(2 + degree, degree);

    for it_ep = 1 : size(ep_list,2)
        ep = ep_list(it_ep)
        for i = 1:length(method)
            clear res_MLSVSK
            for slice = 1 : nslice
                slice

                clear Pf_MLSVSK Pf_MLS Pf_interp2_linear Pf_interp2_cubic
                if strcmp(direction,'vertical')
                    adc_orig = adc_001(:,slice,:,2); [r1,r2,r3] = size(adc_orig);
                    adc_orig = reshape(adc_orig, [r1, r3]);
                elseif strcmp(direction,'horizontal')
                    adc_orig = adc_001(:,:,slice,2);
                end

                % Zeroing nan, inf and negative values
                adc_orig(isinf(adc_orig)) = 0;
                adc_orig(adc_orig < 0 ) = 0;
                adc_orig(isnan(adc_orig)) = 0;

                [f_adc, X_dsites, Y_dsites ,dsites, X_epoints, Y_epoints, epoints] = ...
                    downsample(adc_orig, meshStep);
                % *** The stencil selection and the right hand side **
                idx_nearest = num2cell(knnsearch(dsites, epoints, 'K', n),2);
                stencil = cellfun(@(x) dsites(x,:), idx_nearest, 'UniformOutput', 0 );
                rhs = reshape(f_adc,[],1);
                rhs_cell = cellfun(@(x) rhs(x), idx_nearest, 'UniformOutput',false);

                % *** MLS-VSK ***
                [scaled_ds, ds_scaVal, scaled_ep, ep_scaVal] = scalePoints(X_dsites, Y_dsites, ...
                    f_adc, X_epoints, Y_epoints, method{i});
                scaleStencil = cellfun(@(x) scaled_ds{1}(x,:), idx_nearest, 'UniformOutput', 0 );

                Pf_MLSVSK = cellfun(@(c1,c2,c3,c4,c5) MLS_VSDK(c1,c2,c3,c4,c5, rbf, ep, ...
                    degree, regularization, solver), num2cell(epoints,2), stencil, rhs_cell, ...
                    num2cell(scaled_ep{1},2), scaleStencil);
                Pf_MLSVSK(Pf_MLSVSK < 0 ) = 0;

                Pf_MLSVSK = reshape(Pf_MLSVSK, size(X_epoints));
                res_MLSVSK(slice,:) = [rmse(adc_orig(:), Pf_MLSVSK(:)), total_variation(Pf_MLSVSK),  sharpness_index(Pf_MLSVSK, 0),psnr(Pf_MLSVSK, adc_orig)];
            end

            filename = [path_res,'/res_synth_mls_vsk_matern_ep',num2str(ep),'_degree',num2str(degree),'_',method{i},'.csv'];
            res_MLSVSK = array2table(res_MLSVSK, 'VariableNames', nomi);
            writetable(res_MLSVSK, filename);
            save([path_res,'/res_synth_mls_vsk_matern_ep',num2str(ep),'_degree',num2str(degree),'_',method{i},'.mat'],"res_MLSVSK","-mat")
        end
    end
end

