#!/usr/bin/perl
use strict;
use warnings;
use File::Copy;

my $usage = "
This script re-checks the reads assigned to Viruses in a .blastn.parsed file
against the human genome.
- A read with only a Viruses line that aligns to a human contig with
  >= <min identity> over >= <min coverage> of its length is changed to Homo.
- A read with a Viruses line and a Homo line (its best nt hits tie between a
  virus entry and a human entry) is changed to Ambiguous if it aligns to a
  human contig with >= <min identity> over >= <min coverage for ties> of its
  length. Without such an alignment it stays Viruses: the human-labelled nt entry then
  holds viral sequence (e.g. the viral part of an integration-site clone).

perl $0 <blastn.parsed> <fasta used for blastn> <human genome blast db> [min identity=95] [min coverage=0.9] [min coverage for ties=0.5]

Only contigs whose name starts with \"chr\" (except chrEBV) count as human, so
the viral contigs of GRCh38.d1.vd1 (CMV, HBV, HPV..., chrEBV) are ignored.

Files written next to the parsed file, only when a read is checked/changed:
  <parsed>.genome_blast.tsv         blastn table of the checked reads
  <parsed>.before_genome_filter     copy of the parsed file before the change

Running it again on a filtered file changes nothing.
";

die $usage unless (scalar @ARGV >= 3 && scalar @ARGV <= 6);
my ($parsed, $fasta, $genome_db, $min_ident, $min_cov, $min_cov_tie) = @ARGV;
$min_ident   = 95  unless defined $min_ident;
$min_cov     = 0.9 unless defined $min_cov;
$min_cov_tie = 0.5 unless defined $min_cov_tie;

my $blast_tsv = $parsed.".genome_blast.tsv";
my $backup    = $parsed.".before_genome_filter";
my $query_fa  = $parsed.".genome_query.fa";

# reads assigned to Viruses
my %viral = ();
my %homo_line = (); # reads that also have a Homo line (tie between a virus and a human nt entry)
open(my $IN, "<", $parsed) or die "can not open file $parsed!\n";
while (my $line = <$IN>) {
    next if $line =~ /^#/;
    chomp $line;
    my ($read, $len, $category) = split("\t", $line);
    next unless defined $category;
    $viral{$read} = 1 if $category eq "Viruses";
    $homo_line{$read} = 1 if $category eq "Homo";
}
close $IN;

if (!%viral) {
    print "no read assigned to Viruses in $parsed, nothing to check\n";
    exit 0;
}

# sequences of these reads
my $n_seq = 0;
open(my $FA, "<", $fasta) or die "can not open file $fasta!\n";
open(my $QF, ">", $query_fa) or die "can not write file $query_fa!\n";
my $keep = 0;
while (my $line = <$FA>) {
    if ($line =~ /^>(\S+)/) {
        $keep = defined $viral{$1} ? 1 : 0;
        $n_seq++ if $keep;
    }
    print $QF $line if $keep;
}
close $FA;
close $QF;
die "found $n_seq of ".scalar(keys %viral)." Viruses reads in $fasta\n" if $n_seq != scalar(keys %viral);

# blast against the human genome; same search settings as the nt check
my $tmp_tsv = $blast_tsv.".tmp";
my $com = "blastn -task megablast -word_size 16 -evalue 1e-5 -dust no -num_threads 1 ".
          "-max_target_seqs 20 -query \"$query_fa\" -db \"$genome_db\" ".
          "-outfmt \"6 qseqid sseqid pident length qlen qstart qend sstart send evalue bitscore\" ".
          "-out \"$tmp_tsv\"";
my $status = system($com);
if ($status != 0) {
    unlink $tmp_tsv, $query_fa;
    die "blastn against $genome_db failed (status $status)\n";
}
move($tmp_tsv, $blast_tsv) or die "can not write file $blast_tsv!\n";
unlink $query_fa;

# best human hit that passes the identity and coverage cutoffs
my %human = ();
open(my $BL, "<", $blast_tsv) or die "can not open file $blast_tsv!\n";
while (my $line = <$BL>) {
    chomp $line;
    my ($q, $s, $pident, $alen, $qlen, $qs, $qe, $ss, $se, $evalue, $bits) = split("\t", $line);
    next unless ($s =~ /^chr/ && $s ne "chrEBV");
    next unless $pident >= $min_ident;
    my $cov_cutoff = defined $homo_line{$q} ? $min_cov_tie : $min_cov;
    next unless ($qe - $qs + 1) / $qlen >= $cov_cutoff;
    if (!defined $human{$q} || $bits > $human{$q}[2]) {
        $human{$q} = [$s, $evalue, $bits];
    }
}
close $BL;

my $n_human = scalar(keys %human);
my $n_tie = scalar(grep { defined $homo_line{$_} } keys %viral);
my $n_tie_human = scalar(grep { defined $homo_line{$_} } keys %human);
print scalar(keys %viral), " Viruses reads checked, $n_human match the human genome in $parsed\n";
print "  of these, $n_tie tie with a human nt entry: $n_tie_human match the human genome (-> Ambiguous), ",
      $n_tie - $n_tie_human, " do not (stay Viruses)\n";
exit 0 if $n_human == 0;

# rewrite the parsed file
copy($parsed, $backup) or die "can not write file $backup!\n";
my $tmp_parsed = $parsed.".tmp";
open($IN, "<", $backup) or die "can not open file $backup!\n";
open(my $OUT, ">", $tmp_parsed) or die "can not write file $tmp_parsed!\n";
while (my $line = <$IN>) {
    if ($line !~ /^#/) {
        my @f = split("\t", $line);
        if (defined $f[2] && $f[2] eq "Viruses" && defined $human{$f[0]}) {
            if (defined $homo_line{$f[0]}) {
                # tie with a human nt entry, confirmed by the genome: same line, category Ambiguous
                $f[2] = "Ambiguous";
                $line = join("\t", @f);
            } else {
                my ($s, $evalue) = @{$human{$f[0]}};
                $line = join("\t", $f[0], $f[1], "Homo", "Homo", $s, $evalue)."\n";
            }
        }
    }
    print $OUT $line;
}
close $IN;
close $OUT;
move($tmp_parsed, $parsed) or die "can not replace file $parsed!\n";

exit 0;
