/*
 * Licensed to the Hipparchus project under one or more
 * contributor license agreements.  See the NOTICE file distributed with
 * this work for additional information regarding copyright ownership.
 * The Hipparchus project licenses this file to You under the Apache License, Version 2.0
 * (the "License"); you may not use this file except in compliance with
 * the License.  You may obtain a copy of the License at
 *
 *      https://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */
package org.hipparchus.optim.nonlinear.vector.constrained;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Locale;
import java.util.regex.Pattern;
import java.util.stream.Collectors;
import org.hipparchus.linear.Array2DRowRealMatrix;
import org.hipparchus.linear.ArrayRealVector;
import org.hipparchus.linear.MatrixUtils;
import org.hipparchus.linear.RealVector;

import org.hipparchus.util.FastMath;
import org.hipparchus.optim.nonlinear.scalar.ObjectiveFunction;
import org.junit.jupiter.api.DynamicTest;
import org.junit.jupiter.api.TestFactory;

import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertTrue;
import static org.junit.jupiter.api.Assertions.fail;

class MarosMeszarosQPSolverTest {

    /** Fixed benchmark directory provided by user. */
    private static final Path FIXED_BENCHMARK_DIRECTORY =
            Path.of("org.hipparchus.optim.nonlinear.vector.constrained.maros_meszaros");

    private static final String  VERBOSE_PROPERTY      = "maros.meszaros.verbose";
    private static final String  SKIP_LENGTHY_PROPERTY = "skip.lengthy.tests";
    private static final Pattern LENGTHY_PATTERN       = Pattern.compile("(?:" +
                                                                         "CVXQP[123]_M|GOULDQP[23]|MOSARQP2|QBANDM|QETAMACR|" +
                                                                         "QFFFFF80|QGROW15|QGROW22|QSCAGR25|QSCFXM2|QSCSD1" +
                                                                         ")\\.QPS$");

    @TestFactory
    List<DynamicTest> testBenchmarkQpsProblemsWhenConfigured() {
        final Path benchmarkDir = resolveBenchmarkDirectory();
        final List<Path> problemFiles = listProblemFilesUnchecked(benchmarkDir);
        return problemFiles.stream()
                       .map(file -> DynamicTest.dynamicTest("benchmark: " + stripExtension(file.getFileName().toString()),
                               () -> runSingleFile(file)))
                       .collect(Collectors.toList());
    }

    private Path resolveBenchmarkDirectory() {
        final List<Path> candidates = java.util.Arrays.asList(
                FIXED_BENCHMARK_DIRECTORY,
                Path.of("src", "test", "resources")
                     .resolve(FIXED_BENCHMARK_DIRECTORY),
                Path.of("hipparchus-optim", "src", "test", "resources")
                     .resolve(FIXED_BENCHMARK_DIRECTORY),
                Path.of("org", "hipparchus", "optim", "nonlinear", "vector", "constrained", "maros_meszaros"),
                Path.of("src", "test", "resources", "org", "hipparchus", "optim", "nonlinear", "vector", "constrained", "maros_meszaros"),
                Path.of("hipparchus-optim", "src", "test", "resources", "org", "hipparchus", "optim", "nonlinear", "vector", "constrained", "maros_meszaros")
        );

        for (Path candidate : candidates) {
            if (Files.isDirectory(candidate)) {
                return candidate;
            }
        }

        fail("QPS benchmark directory not found. Expected folder: " +
                FIXED_BENCHMARK_DIRECTORY +
                " (or same under src/test/resources / hipparchus-optim/src/test/resources)");
        return null;
    }

    private List<Path> listProblemFilesUnchecked(final Path directory) {
        try {

            final List<Path> files = Files.walk(directory)
                                          .filter(Files::isRegularFile)
                                          .filter(this::isQpsFile)
                                          .filter(this::doRun)
                                          .sorted()
                                          .collect(Collectors.toList());
            assertFalse(files.isEmpty(), "No QPS problem files found in benchmark directory: " + directory);
            return files;
        } catch (IOException e) {
            throw new IllegalStateException(e);
        }
    }

    private boolean isQpsFile(final Path path) {
        final String name = path.getFileName().toString().toLowerCase(Locale.ROOT);
        return name.endsWith(".qps") || name.endsWith(".sif") || name.endsWith(".mps");
    }

    private boolean doRun(final Path path) {
        final boolean skipLengthy = Boolean.parseBoolean(System.getProperty(SKIP_LENGTHY_PROPERTY, "false"));
        final boolean isLengthy   = LENGTHY_PATTERN.matcher(path.getFileName().toString()).matches();
        return !(skipLengthy && isLengthy);
    }

    private String stripExtension(final String name) {
        final int idx = name.lastIndexOf('.');
        return idx > 0 ? name.substring(0, idx) : name;
    }

    private void runSingleFile(final Path file) {
        final MarosMeszarosDenseProblemLoader loader = new MarosMeszarosDenseProblemLoader();
        final MarosMeszarosDenseProblemLoader.DenseQPProblem problem;
        try {
            problem = loader.loadDenseProblem(file);
        } catch (IOException e) {
            throw new IllegalStateException("Failed to load QPS file: " + file, e);
        }

        final boolean verbose = Boolean.parseBoolean(System.getProperty(VERBOSE_PROPERTY, "false"));
        if (verbose) {
            System.out.println("[MarosMeszarosQPSolverTest] START " + problem.getName() +
                               " file=" + file.getFileName());
        }

        if (problem.isTooLargeForDense()) {
            if (verbose) {
                System.out.println("[MarosMeszarosQPSolverTest] SKIP " + problem.getName() +
                                   " reason=Problem too large for dense solver materialization: " +
                                   problem.getName() + " n=" + problem.getVariableCount() +
                                   ". Increase -Dmaros.meszaros.max.dense.variables if you want to run it.");
            }
            return;
        }

        try {
            final LagrangeSolution solution = runSingle(problem);
            if (verbose) {
                System.out.println("[MarosMeszarosQPSolverTest] PASS " + problem.getName() +
                                   " expectedValue=" + problem.getExpectedValue() +
                                   " actualValue=" + solution.getValue());
            }
        } catch (AssertionError | RuntimeException ex) {
            if (verbose) {
                System.out.println("[MarosMeszarosQPSolverTest] FAIL " + problem.getName() +
                                   " reason=" + ex.getMessage());
            }
            throw ex;
        }
    }

    private LagrangeSolution runSingle(final MarosMeszarosDenseProblemLoader.DenseQPProblem problem) {
        final QPDualActiveSolver  solver = new QPDualActiveSolver ();
        final QPDualActiveSolverOption option=new QPDualActiveSolverOption();
        option.setEps(1.0e-9);
        // The solver now uses only the regular convergence tolerance.

        final LagrangeSolution solution = solve(solver,option, problem);

        if (Boolean.parseBoolean(System.getProperty(VERBOSE_PROPERTY, "false")) &&
            solution.getX().getDimension() > 0) {
            printKktResiduals(problem, solution);
        }

        if (!problem.hasExpectedValue()) {
            fail("Missing expected objective value for problem " + problem.getName() +
                 ". Check 00readme.qp OPT parsing.");
        }

        if (Boolean.parseBoolean(System.getProperty(VERBOSE_PROPERTY, "true"))) {
            if(solution.getX().getDimension()==0)System.out.println("[MarosMeszarosQPSolverTest] " + problem.getName() +
                               
                               " error code=" + solution.getLambda());
        }

        final double fExpected = problem.getExpectedValue();
        final double absTol = problem.getValueTolerance();
        final double tolF = absTol * (FastMath.abs(fExpected) + 1.0);
        if (fExpected != 0.0) {
            assertTrue(FastMath.abs(solution.getValue() - fExpected) <  tolF, problem.getName()+";expected:"+fExpected+"--value:"+solution.getValue());
         } else {
            assertTrue(FastMath.abs(solution.getValue()) < absTol,problem.getName()+";expected:"+fExpected+"--value:"+solution.getValue());
}
       
        return solution;
    }

    /**
     * Print the absolute KKT residuals of the returned solution for the original
     * QP, without the solver's Hessian regularization.
     * <p>
     * Multipliers are ordered as equalities, inequalities, lower bounds and
     * upper bounds. The stationarity residual uses the Lagrangian convention
     * {@code grad(f) - A^T lambda}, with inequalities expressed as nonnegative
     * slacks. All reported residuals are infinity norms (maximum violations
     * for feasibility). Infinite bounds have no complementarity term and their
     * multipliers must be zero. Diagnostics do not affect the test assertions.
     * </p>
     * @param problem original benchmark problem
     * @param solution solution returned by the solver
     */
    private void printKktResiduals(final MarosMeszarosDenseProblemLoader.DenseQPProblem problem,
                                   final LagrangeSolution solution) {
        final RealVector x = solution.getX();
        final RealVector lambda = solution.getLambda();
        final int n = x.getDimension();

        // Read-only views of the original coefficients: no additional dense matrix copy.
        final RealVector stationarity = new Array2DRowRealMatrix(problem.getH(), false).operate(x);
        stationarity.combineToSelf(1.0, 1.0, new ArrayRealVector(problem.getC(), false));

        double equalityViolation = 0.0;
        double inequalityViolation = 0.0;
        double boundsViolation = 0.0;
        double complementarity = 0.0;
        double dualViolation = 0.0;

        // Equality multipliers are unrestricted in sign.
        int offset = 0;
        for (int i = 0; i < problem.getAeq().length; ++i) {
            final RealVector a = new ArrayRealVector(problem.getAeq()[i], false);
            final double residual = a.dotProduct(x) - problem.getBeq()[i];
            equalityViolation = FastMath.max(equalityViolation, FastMath.abs(residual));
            stationarity.combineToSelf(1.0, -lambda.getEntry(offset++), a);
        }

        // General inequalities: Aiq * x - biq >= 0.
        for (int i = 0; i < problem.getAiq().length; ++i) {
            final RealVector a = new ArrayRealVector(problem.getAiq()[i], false);
            final double slack = a.dotProduct(x) - problem.getBiq()[i];
            final double multiplier = lambda.getEntry(offset++);
            inequalityViolation = FastMath.max(inequalityViolation, -slack);
            dualViolation = FastMath.max(dualViolation, -multiplier);
            complementarity = FastMath.max(complementarity, FastMath.abs(multiplier * slack));
            stationarity.combineToSelf(1.0, -multiplier, a);
        }

        // Bounds are represented by x - lb >= 0 and ub - x >= 0.
        for (int i = 0; i < n; ++i) {
            final double lower = problem.getLowerBound()[i];
            final double upper = problem.getUpperBound()[i];
            final double lowerMultiplier = lambda.getEntry(offset + i);
            final double upperMultiplier = lambda.getEntry(offset + n + i);

            if (Double.isFinite(lower)) {
                final double slack = x.getEntry(i) - lower;
                boundsViolation = FastMath.max(boundsViolation, -slack);
                dualViolation = FastMath.max(dualViolation, -lowerMultiplier);
                complementarity = FastMath.max(complementarity, FastMath.abs(lowerMultiplier * slack));
                stationarity.addToEntry(i, -lowerMultiplier);
            } else {
                dualViolation = FastMath.max(dualViolation, FastMath.abs(lowerMultiplier));
            }

            if (Double.isFinite(upper)) {
                final double slack = upper - x.getEntry(i);
                boundsViolation = FastMath.max(boundsViolation, -slack);
                dualViolation = FastMath.max(dualViolation, -upperMultiplier);
                complementarity = FastMath.max(complementarity, FastMath.abs(upperMultiplier * slack));
                stationarity.addToEntry(i, upperMultiplier);
            } else {
                dualViolation = FastMath.max(dualViolation, FastMath.abs(upperMultiplier));
            }
        }

        final double primalViolation = FastMath.max(equalityViolation,
                                                    FastMath.max(inequalityViolation, boundsViolation));
        System.out.printf(Locale.ROOT,
                          "[MarosMeszarosQPSolverTest] KKT %s stationarity=%.6e " +
                          "equalityViolation=%.6e inequalityViolation=%.6e boundsViolation=%.6e " +
                          "primalViolation=%.6e complementarity=%.6e dualViolation=%.6e " +
                          "lambdaNorm=%.6e%n",
                          problem.getName(), stationarity.getLInfNorm(),
                          equalityViolation, inequalityViolation, boundsViolation, primalViolation,
                          complementarity, dualViolation, lambda.getLInfNorm());
    }

    private LagrangeSolution solve(final QPDualActiveSolver solver,QPDualActiveSolverOption option,
                                   final MarosMeszarosDenseProblemLoader.DenseQPProblem problem) {
        
        
        final QuadraticFunction q = new QuadraticFunction(problem.getH(), problem.getC(), problem.getConstantTerm());
        final ObjectiveFunction objectiveFunction = new ObjectiveFunction(q);
        final boolean hasEq = problem.getAeq().length > 0;
        final boolean hasIq = problem.getAiq().length > 0;
                              
        final LinearEqualityConstraint eq = hasEq ?
                new LinearEqualityConstraint(problem.getAeq(), problem.getBeq()) :
                null;
        final LinearInequalityConstraint iq = hasIq ?
                new LinearInequalityConstraint(problem.getAiq(), problem.getBiq()) :
                null;
        final LinearBoundedConstraint bq=new LinearBoundedConstraint(MatrixUtils.createRealIdentityMatrix(problem.getVariableCount()),new ArrayRealVector(problem.getLowerBound()),new ArrayRealVector(problem.getUpperBound()));
         return solver.optimize(option,objectiveFunction, eq, iq,bq);
    }
}
