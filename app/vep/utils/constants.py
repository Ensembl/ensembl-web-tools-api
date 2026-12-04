"""Constants shared by the VEP utilities."""

# Keyword arguments for the calls that read a results VCF as text: gzip.open,
# bytes.decode and subprocess. VCF is UTF-8, but VEP copies header lines through
# unchanged, so an output VCF can hold bytes that are not. Such a byte becomes
# U+FFFD, the replacement character, where the default would raise an error.
DECODING_OPTIONS = {"encoding": "utf-8", "errors": "replace"}
