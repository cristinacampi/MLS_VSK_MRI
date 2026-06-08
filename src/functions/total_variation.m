function tv = total_variation(image)
    % Compute the image gradient (differences in x and y direction)
    [dx, dy] = gradient(double(image)); % Compute gradients

    % Compute total variation
    tv = sum(sum(abs(dx) + abs(dy)));  % Sum the absolute gradient values
end
