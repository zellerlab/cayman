from . import test_annotation_cli, test_threshold_table, test_sustrate_table, test_CazyAnnotator, test_sequences

# run with: python -m unittest discover -s tests -t . -v

def load_tests(loader, suite, pattern):
    suite.addTests(loader.loadTestsFromModule(test_sequences))
    suite.addTests(loader.loadTestsFromModule(test_threshold_table))
    suite.addTests(loader.loadTestsFromModule(test_sustrate_table))
    suite.addTests(loader.loadTestsFromModule(test_CazyAnnotator))
    suite.addTests(loader.loadTestsFromModule(test_annotation_cli))
    return suite