package org.broadinstitute.hellbender.testutils;

import org.broadinstitute.hellbender.Main;
import org.broadinstitute.hellbender.exceptions.UserException;
import org.broadinstitute.hellbender.utils.Utils;
import org.testng.SkipException;

import java.io.File;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.nio.file.StandardCopyOption;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/**
 * Runs the command lines of GATK's integration tests with GATK or with rgatk.
 *
 * SUITE_RGATK: the rgatk executable; unset runs GATK in process.
 * SUITE_LOG:   directory that gets one subdirectory per call (test name and call number) with
 *              args, exit, stderr and a copy of the output.
 *
 * rgatk's usage errors (exit 2) become a skipped test, its runtime errors (exit 1) a
 * UserException.BadInput. Tools rgatk does not have always run in GATK.
 */
public final class RgatkBridge {
    private static final Set<String> RGATK_TOOLS = Set.of("HaplotypeCaller", "GenotypeGVCFs");
    private static final Map<String, Integer> CALLS = new HashMap<>();

    private RgatkBridge() {}

    public static synchronized Object run(final String[] argv) {
        final String rgatk = System.getenv("SUITE_RGATK");
        final boolean useRgatk = rgatk != null && RGATK_TOOLS.contains(argv[0]);
        final String test = testName();
        final int n = CALLS.merge(test, 1, Integer::sum);
        final Path log = Paths.get(System.getenv("SUITE_LOG"), test + "." + n);
        final String[] args = portable(argv, useRgatk);
        try {
            Files.createDirectories(log);
            Files.write(log.resolve("args"), Arrays.asList(args));
            if (useRgatk) {
                return runRgatk(rgatk, args, log);
            }
            // As in a fresh gatk process; most tests reset it themselves.
            Utils.resetRandomGenerator();
            try {
                final Object result = new Main().instanceMain(args);
                Files.writeString(log.resolve("exit"), "0\n");
                return result;
            } catch (final RuntimeException e) {
                Files.writeString(log.resolve("exit"), "1\n");
                Files.writeString(log.resolve("stderr"), e + "\n");
                throw e;
            } finally {
                keepOutput(args, log);
            }
        } catch (final IOException e) {
            throw new RuntimeException(e);
        }
    }

    private static Object runRgatk(final String rgatk, final String[] args, final Path log) throws IOException {
        final List<String> command = new ArrayList<>(List.of(rgatk));
        command.addAll(Arrays.asList(args));
        final File err = log.resolve("stderr").toFile();
        final int exit;
        try {
            exit = new ProcessBuilder(command).redirectErrorStream(true).redirectOutput(err).start().waitFor();
        } catch (final InterruptedException e) {
            throw new RuntimeException(e);
        }
        Files.writeString(log.resolve("exit"), exit + "\n");
        keepOutput(args, log);
        final String message = Files.readString(err.toPath(), StandardCharsets.UTF_8);
        if (exit == 2) {
            throw new SkipException("rgatk refused: " + message);
        }
        if (exit != 0) {
            throw new UserException.BadInput("rgatk exit " + exit + ": " + message);
        }
        return null;
    }

    /** AVX_LOGLESS_CACHING needs an x86 CPU: GATK gets the Java PairHMM, which is what rgatk computes. */
    private static String[] portable(final String[] argv, final boolean forRgatk) {
        final List<String> out = new ArrayList<>();
        for (int i = 0; i < argv.length; i++) {
            final boolean avx = argv[i].matches("-{1,2}(pairHMM|pair-hmm-implementation)")
                    && i + 1 < argv.length && argv[i + 1].startsWith("AVX_LOGLESS_CACHING");
            if (!avx) {
                out.add(argv[i]);
                continue;
            }
            if (!forRgatk) {
                out.add(argv[i]);
                out.add("LOGLESS_CACHING");
            }
            i++;
        }
        return out.toArray(new String[0]);
    }

    private static void keepOutput(final String[] args, final Path log) throws IOException {
        for (int i = 0; i + 1 < args.length; i++) {
            if (args[i].matches("-O|--O|--output")) {
                final Path out = Paths.get(args[i + 1]);
                if (Files.isRegularFile(out)) {
                    final String name = out.toString().endsWith(".gz") ? "output.vcf.gz" : "output.vcf";
                    Files.copy(out, log.resolve(name), StandardCopyOption.REPLACE_EXISTING);
                }
            }
        }
    }

    /** The outermost method of a test class on the stack. */
    private static String testName() {
        String name = "unknown";
        for (final StackTraceElement f : new Throwable().getStackTrace()) {
            if (f.getClassName().endsWith("Test") && !f.getClassName().endsWith("CommandLineProgramTest")) {
                name = f.getClassName().replaceAll(".*\\.", "") + "." + f.getMethodName();
            }
        }
        return name;
    }
}
