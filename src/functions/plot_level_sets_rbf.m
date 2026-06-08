function plot_level_sets_rbf(rbf, f, dsites, ep, center, levels, scale_function_name)

    % New epoints and dsites with added coordinate for VSDK interpolation
    DM_eval_rbf = DistanceMatrix(dsites,dsites);
    EM_rbf = rbf(ep,DM_eval_rbf);
    figure
    imagesc(f);
    hold on
    [M,c] = contour(reshape(EM_rbf(:,center),size(f,1),size(f,2)),levels,'m');
    title([scale_function_name ' - basis function centered in ' num2str(center)])
    
end