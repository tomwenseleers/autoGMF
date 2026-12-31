# Inspecting Fisher-information component penalties across signal strengths
# Example: 120 samples x 80 taxa ecological count matrix
strengths <- c(300, 600, 1500, 4000)

# 1. Prediction-error penalties under uniform information (Gaussian/equal-depth)
component_price(rows = 120, columns = 80, strength = strengths, ic = "prediction")

# 2. Support-detection penalties with heterogeneous sequencing depth (fraction_rows = 0.5)
component_price(rows = 120, columns = 80, strength = 1500,
                ic = "support", fraction_rows = 0.5, alpha = 0.05)

# 3. Adding combinatorial support search code length for 10 active taxa out of 80
code_sparse <- log(80) + lchoose(80, 10)
component_price(rows = 120, columns = 10, strength = 1500,
                ic = "support", code = code_sparse, alpha = 0.05)
