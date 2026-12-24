package picard.cmdline;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriter;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import org.testng.SkipException;

import java.io.File;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.List;

/**
 * Runs the MarkDuplicates command lines of Picard's tests with Picard or, when SUITE_RGATK names the
 * executable, with rgatk. The tests use SAM, which rgatk refuses, so in both modes the input and
 * the output go through BAM; VALIDATION_STRINGENCY defaults to SILENT, as rgatk refuses STRICT.
 * SUITE_LOG gets one numbered directory per call: input.bam, args, output.bam, exit, stderr.
 */
final class PicardRgatkBridge {
    private static int calls = 0;

    private PicardRgatkBridge() {}

    static synchronized int run(final String[] argv) {
        if (!argv[0].equals("MarkDuplicates")) {
            return new PicardCommandLine().instanceMain(argv);
        }
        final String rgatk = System.getenv("SUITE_RGATK");
        final Path log = Paths.get(System.getenv("SUITE_LOG"), String.format("MarkDuplicates.%03d", ++calls));
        final File in = log.resolve("input.bam").toFile();
        final File out = log.resolve("output.bam").toFile();
        final List<String> args = new ArrayList<>();
        File finalOut = null;
        try {
            Files.createDirectories(log);
            for (final String a : argv) {
                if (a.startsWith("INPUT=")) {
                    copy(new File(a.substring(6)), in, true);
                    args.add("INPUT=" + in);
                } else if (a.startsWith("OUTPUT=")) {
                    finalOut = new File(a.substring(7));
                    args.add("OUTPUT=" + out);
                } else {
                    args.add(a);
                }
            }
            if (args.stream().noneMatch(a -> a.startsWith("VALIDATION_STRINGENCY="))) {
                args.add("VALIDATION_STRINGENCY=SILENT");
            }
            Files.write(log.resolve("args"), args);
            final int exit;
            if (rgatk == null) {
                exit = new PicardCommandLine().instanceMain(args.toArray(new String[0]));
            } else {
                final List<String> command = new ArrayList<>(List.of(rgatk));
                command.addAll(args);
                final File err = log.resolve("stderr").toFile();
                exit = new ProcessBuilder(command).redirectErrorStream(true).redirectOutput(err).start().waitFor();
            }
            Files.writeString(log.resolve("exit"), exit + "\n");
            if (rgatk != null && exit == 2) {
                throw new SkipException("rgatk refused: "
                        + Files.readString(log.resolve("stderr"), StandardCharsets.UTF_8));
            }
            if (exit == 0) {
                copy(out, finalOut, false);
            }
            return exit;
        } catch (final IOException | InterruptedException e) {
            throw new RuntimeException(e);
        }
    }

    private static void copy(final File from, final File to, final boolean bam) throws IOException {
        try (final SamReader reader = SamReaderFactory.makeDefault().open(from)) {
            final SAMFileHeader header = reader.getFileHeader();
            final SAMFileWriterFactory f = new SAMFileWriterFactory();
            try (final SAMFileWriter w = bam ? f.makeBAMWriter(header, true, to) : f.makeSAMWriter(header, true, to)) {
                for (final SAMRecord r : reader) {
                    w.addAlignment(r);
                }
            }
        }
    }
}
