
function plot_level_sets_scale_function(rbf, f, dsites, scale_ds, ep, center, levels, scale_function_name)
    
    scale_dsites = reshape(scale_ds,[],1);
    
    % New epoints and dsites with added coordinate for VSDK interpolation
    dsites_vsdk = [dsites scale_dsites];
    DM_eval_adc = DistanceMatrix(dsites_vsdk,dsites_vsdk);
    EM_adc = rbf(ep,DM_eval_adc);
    %rbf_choose = reshape(EM(:,167),size(f_orig,1),size(f_orig,2));
    
    figure
    imagesc(f);
    hold on
    [M,c]= contour(reshape(EM_adc(:,center),size(f,1),size(f,2)),levels,'m');
    title([scale_function_name ' - basis function centered in ' num2str(center)])
   
end