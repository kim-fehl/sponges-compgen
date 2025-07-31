
#!/usr/bin/env perl
use strict;
use warnings;

# Script to process FASTA headers from
# `agat_sp_extract_sequences.pl --keep_parent_attributes --protein`
# output to standardized format GeneID.IsoformXNumber
# Usage: perl process_refseq_headers.pl <abbr> <input_faa> <output_faa>

my $species_abbr = $ARGV[0];
my $input_file = $ARGV[1];
my $output_file = $ARGV[2];

open my $in_fh, '<', $input_file or die "Cannot open input file $input_file: $!";
open my $out_fh, '>', $output_file or die "Cannot open output file $output_file: $!";

while (my $line = <$in_fh>) {
    if ($line =~ /^>/) {
        my ($gid) = $line =~ /GeneID:(\d+)/;
        my ($iso) = $line =~ /isoform\s+(X\d+)/;
        $iso ||= "X0";
        $line = ">$species_abbr.refseq.$gid.$iso\n";
    }
    print $out_fh $line;
}

close $in_fh;
close $out_fh;