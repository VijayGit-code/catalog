import com.google.gson.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.math.BigInteger;
import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;

public class Main1 {

    public static void main(String[] args) throws Exception {
        // Path to JSON file
        String jsonPath = "C:\\Users\\VIJAY\\Desktop\\new\\data\\test_case1.json";
        String jsonString = new String(Files.readAllBytes(Paths.get(jsonPath)));

        // Parse JSON with Gson
        JsonObject jsonObject = JsonParser.parseString(jsonString).getAsJsonObject();
        JsonObject keys = jsonObject.getAsJsonObject("keys");
        int n = keys.get("n").getAsInt();
        int k = keys.get("k").getAsInt();

        // We'll collect up to k points (x,y)
        List<Integer> xs = new ArrayList<>();
        List<BigDecimal> ys = new ArrayList<>();

        for (Map.Entry<String, JsonElement> entry : jsonObject.entrySet()) {
            if (entry.getKey().equals("keys")) continue;
            if (xs.size() >= k) break; // we only need k points

            int x;
            try {
                x = Integer.parseInt(entry.getKey());
            } catch (NumberFormatException ex) {
                continue; // skip any non-integer keys if present
            }

            JsonObject valObj = entry.getValue().getAsJsonObject();

            // read base and value (strings)
            String baseStr = valObj.get("base").getAsString();
            String value = valObj.get("value").getAsString();

            int base = Integer.parseInt(baseStr);

            // Use BigInteger for decoding large base-encoded numbers
            BigInteger bigY;
            try {
                bigY = new BigInteger(value, base);
            } catch (NumberFormatException ex) {
                // If value contains letters for bases > 10, BigInteger will handle them if valid.
                throw new IllegalArgumentException("Failed to decode value '" + value + "' in base " + base, ex);
            }

            BigDecimal y = new BigDecimal(bigY); // exact integer -> exact BigDecimal
            xs.add(x);
            ys.add(y);
        }

        if (xs.size() < k) {
            throw new IllegalStateException("Not enough valid points found. Found " + xs.size() + ", need " + k);
        }

        // Build augmented matrix (k x (k+1)) with BigDecimal
        MathContext mc = new MathContext(50, RoundingMode.HALF_EVEN); // 50 digits precision (adjust as needed)
        BigDecimal[][] aug = new BigDecimal[k][k + 1];

        for (int i = 0; i < k; i++) {
            int xi = xs.get(i);
            // compute descending powers: x^(k-1), x^(k-2), ..., x^0
            BigDecimal pow = BigDecimal.ONE;
            // precompute x^(k-1) by multiplying
            for (int p = 0; p < k - 1; p++) {
                pow = pow.multiply(BigDecimal.valueOf(xi), mc);
            }
            for (int j = 0; j < k; j++) {
                aug[i][j] = pow; // coefficient for x^(k-1 - j)
                // next lower power: divide by x (safe because xi integer >= 0; but if xi==0 handle separately)
                if (xi != 0) {
                    pow = pow.divide(BigDecimal.valueOf(xi), mc);
                } else {
                    // if x == 0, powers go: 0^(k-1)=0 for k-1>0, final 0^0 = 1; handle explicitly
                    // compute power by direct exponent:
                    int exp = k - 1 - (j + 1);
                    if (exp >= 0) {
                        pow = BigDecimal.ZERO;
                    } else {
                        pow = BigDecimal.ONE;
                    }
                }
            }
            aug[i][k] = ys.get(i); // RHS
        }

        // Solve using BigDecimal Gaussian elimination
        BigDecimal[] solution = gaussianEliminationBigDecimal(aug, mc);

        // solution array corresponds to coefficients [a_{k-1}, a_{k-2}, ..., a_0]
        BigDecimal constantC = solution[k - 1]; // a_0 (constant term) is last element

        System.out.println("Found coefficients (highest degree first):");
        for (int i = 0; i < solution.length; i++) {
            System.out.println("a_" + (k - 1 - i) + " = " + solution[i].toPlainString());
        }
        System.out.println("\nConstant c = " + constantC.toPlainString());
    }

    /**
     * Gaussian elimination for augmented matrix (n x n+1) using BigDecimal.
     * Returns solution vector of length n.
     */
    public static BigDecimal[] gaussianEliminationBigDecimal(BigDecimal[][] mat, MathContext mc) {
        int n = mat.length;

        // Forward elimination
        for (int col = 0; col < n; col++) {
            // Find pivot row (largest absolute value in column 'col')
            int pivotRow = col;
            BigDecimal maxAbs = mat[col][col].abs();
            for (int r = col + 1; r < n; r++) {
                BigDecimal candidate = mat[r][col].abs();
                if (candidate.compareTo(maxAbs) > 0) {
                    maxAbs = candidate;
                    pivotRow = r;
                }
            }

            // Swap if needed
            if (pivotRow != col) {
                BigDecimal[] tmp = mat[col];
                mat[col] = mat[pivotRow];
                mat[pivotRow] = tmp;
            }

            // Check for zero pivot
            if (mat[col][col].compareTo(BigDecimal.ZERO) == 0) {
                throw new ArithmeticException("Matrix is singular or nearly singular (zero pivot at row " + col + ")");
            }

            // Normalize pivot row to 1
            BigDecimal pivotInv = BigDecimal.ONE.divide(mat[col][col], mc);
            for (int j = col; j <= n; j++) {
                mat[col][j] = mat[col][j].multiply(pivotInv, mc);
            }

            // Eliminate below
            for (int r = col + 1; r < n; r++) {
                BigDecimal factor = mat[r][col];
                if (factor.compareTo(BigDecimal.ZERO) == 0) continue;
                for (int c = col; c <= n; c++) {
                    BigDecimal prod = mat[col][c].multiply(factor, mc);
                    mat[r][c] = mat[r][c].subtract(prod, mc);
                }
            }
        }

        // Back substitution
        BigDecimal[] sol = new BigDecimal[n];
        for (int i = n - 1; i >= 0; i--) {
            BigDecimal sum = mat[i][n]; // RHS
            for (int j = i + 1; j < n; j++) {
                BigDecimal prod = mat[i][j].multiply(sol[j], mc);
                sum = sum.subtract(prod, mc);
            }
            // mat[i][i] should be 1 after normalization
            sol[i] = sum.divide(mat[i][i], mc);
        }

        return sol;
    }
}
