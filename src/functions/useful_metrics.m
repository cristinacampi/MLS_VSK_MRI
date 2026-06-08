function metrics = useful_metrics(f_orig,th,reconstructed_adc)
     
    f_orig_vect = f_orig(:);
    reconstructed_adc_vect = reconstructed_adc(:);

    norm_factor = norm(f_orig(:)) * norm(reconstructed_adc(:));

    %number of non-zero pixel
    num_nz_pixel = numel(find(f_orig_vect>th));
    %num_pixel = size(f_orig,2)*size(f_orig,1);

    diff = f_orig_vect(f_orig_vect>th)-reconstructed_adc_vect(f_orig_vect>th);
    abs_diff = abs(diff);
     
    %mean_abs_diff = sum(abs_diff)/num_nz_pixel;
    %mean_rel_diff = sum(abs_diff./f_orig_vect(f_orig_vect>th))/num_nz_pixel;
    RMSE = rmse(f_orig, reconstructed_adc, 'all');
    mean_frob = norm(abs(f_orig_vect - reconstructed_adc_vect),"fro");
    similarity_index = ssim(reconstructed_adc,f_orig);
    %contrast_index = ssim(reconstructed_adc,f_orig,'Exponents',[0 1 0]);
    %lum_index = ssim(reconstructed_adc,f_orig,'Exponents',[1 0 0]);
    %struct_index = ssim(reconstructed_adc,f_orig,'Exponents',[0 0 1]);
    peaksnr = psnr(reconstructed_adc,f_orig);
    cross_corr = corr2(f_orig, reconstructed_adc)/norm_factor;

    %maxerr = norm(reconstructed_adc_vect-f_orig_vect,inf);
    mse_err = immse(reconstructed_adc_vect, f_orig_vect);
    %rms_err = sqrt(mean((reconstructed_adc_vect-f_orig_vect).^2));

    metrics = {mse_err, RMSE , mean_frob, similarity_index, peaksnr, cross_corr};

end