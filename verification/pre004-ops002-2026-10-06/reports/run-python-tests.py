import pathlib
import sys
import unittest

def main():
    baseline = pathlib.Path(sys.argv[1]).resolve()
    from sequenza import c_pileup, c_seqz
    for module in (c_pileup, c_seqz):
        module_path = pathlib.Path(module.__file__).resolve()
        if not module_path.is_relative_to(baseline / "python-build"):
            raise RuntimeError(f"Not a fresh extension: {module_path}")
        print(f"Fresh extension: {module_path}", flush=True)
    names = [
        "test.test_commands.TestCanonicalRegionSelection",
        "test.test_commands.TestReferenceConsistencyPreflight",
        "test.test_commands.TestPartitionCleanup",
        "test.test_pileup.TestPileupGrammar",
        "test.test_seqz",
        "test.test_fasta",
        "test.test_misc",
        "test.test_izip.TestIzip.test_split_coordinates_parses_record",
        "test.test_izip.TestIzip.test_three_way_zip_empty_inputs",
        "test.test_izip.TestIzip.test_three_way_zip_boundary_end_is_exclusive",
        "test.test_izip.TestIzip.test_three_way_zip_chromosome_transition_and_missing_positions",
        "test.test_izip.TestIzip.test_three_way_zip_tumor_exhaustion_stops_output",
        "test.test_izip.TestIzip.test_three_way_zip_gc_window_alignment",
        "test.test_izip.TestIzip.test_iter_raw_seqz_lines_cpp_matches_python_reference",
        "test.test_izip.TestIzip.test_iter_raw_seqz_lines_cpp_matches_python_rounding_tie",
    ]
    suite = unittest.defaultTestLoader.loadTestsFromNames(names)
    count = suite.countTestCases()
    if count == 0:
        raise RuntimeError("No tests selected")
    result = unittest.TextTestRunner(verbosity=2).run(suite)
    if result.testsRun != count or result.skipped or not result.wasSuccessful():
        raise SystemExit(1)
    print(f"PASS: {result.testsRun} tests; 0 failures/errors/skips")

if __name__ == "__main__":
    main()
