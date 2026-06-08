
function plot_error(f_orig, reconstruction, title_string_abs_err, title_string_rel_err, folder)

    figure;
    subplot(1,2,1)
    imagesc(abs(f_orig-reconstruction))
    title(title_string_abs_err)
    axis square
    subplot(1,2,2)
    imagesc(abs(f_orig-reconstruction)./abs(f_orig))
    title(title_string_rel_err)
    axis square

    % save image
    fullFileName = fullfile(folder, [title_string_abs_err '.png']);
    saveas(gcf, fullFileName);
end