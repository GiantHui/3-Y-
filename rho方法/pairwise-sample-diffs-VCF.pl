#!/usr/bin/perl

#this script reads a VCF and it counts how many genotype differences there are between two chosen samples
#if it works, you should thank Anders Bergström

use strict;
use Getopt::Long;
use List::MoreUtils qw(first_index);
use Data::Dumper;

my $logVariants;	#prints out every variant with its classification/allele pattern between the compared samples
my $countDerived;	#count the number of derived variants, rather than non-ref. Requires the presence of the AA flag (see details below)
my $includeIndels;	#will include indel variants in comparisons, default is to exclude them
my $diploid;	#for data called as diploid

GetOptions ("logVariants" => \$logVariants, "countDerived" => \$countDerived, "includeIndels" => \$includeIndels, "diploid" => \$diploid);

my ($vcf,@inSamples) = @ARGV;

open(VCF, $vcf) || die "Could not read input file $vcf\n";

my %samples; foreach (@inSamples) { $samples{$_} = "NA" }	#this will later hold sample indices
my %comp = ();	#a hash holding counts of all observed genotype combinations: comp{"0 1"} = <n>

while (my $line = <VCF>) {
        if ($line =~ m/^#/) {
                if ($line =~ m/^#CHROM/) {
                	#parse header
                        chomp($line);
                        my ($chr,$pos,$id,$ref,$alt,$qual,$filter,$info,$format,@headSamples) = split(/\t/,$line);
			
			foreach my $sample (keys(%samples)) {
				my $idx = first_index {$_ eq $sample } @headSamples;
				$samples{$sample} = $idx;
			}
			
		}
	} else {
		#process VCF line
               	chomp($line);
		my ($chr,$pos,$id,$ref,$alt,$qual,$filter,$info,$format,@vcfSamples) = split(/\t/,$line);
	
		#filter?

		#count the number of alleles
		my @alleles = ($ref,split(/,/,$alt));
		my $nrAlleles = @alleles;  

		#grab the ancestral allele from the INFO field - must be encoded in the "AA" tag, and expects it as one of the numbers representing the very alleles present in the ref and alt field of the VCF. Caution required.
		my $AA = ".";
		if ($countDerived && $info =~ m/AA=([\d\.])/) {
			$AA = $1;
		}

		#find the field index of the genotype field
		my $GTfield;
		my @format = split(/:/,$format);
		foreach my $field (@format) {	
			my $GTfield = first_index {$_ eq "GT"} @format;
		}

		#pull out genotypes - in order given by user, so as to always maintain that order in comparisons
		my @GTs = ();
		foreach my $sample (@inSamples) {
			my $idx = $samples{$sample};
			my @sampleFields = split(/:/,$vcfSamples[$idx]);
			my $GT = $sampleFields[$GTfield];
			
			#if the genotype is that of an indel allele, set to missing (unless flag given by user)
			if (!defined($includeIndels) && length($alleles[$GT]) != length($ref)) {
				$GT = ".";
			}

			if ($countDerived) {
				#if we are counting derived rather than non-ref, convert allele codes to reflect ancestral state
				$GT = convertAlleleCode($GT,$AA,$nrAlleles);
			}

			push(@GTs,$GT);
		}

		#add to counter hash
		my $GTstring = join("\t",@GTs);
		if (defined($comp{$GTstring})) {
			$comp{$GTstring}++;
		} else {
			$comp{$GTstring} = 1;
		}

		#log
		if ($logVariants) {
			print join("\t",($chr,$pos,$id,$ref,$alt,$info,$GTstring)),"\n";
		}

	}

}

close(VCF);

#output: collect info and provide a summary of sites relevant for computing substitutions per site between the two samples
my $diffCount = 0;
my $diffCountNonRefSample1 = 0;
my $diffCountNonRefSample2 = 0;
my $siteCount = 0;

print "#",join("\t",@inSamples),"\tnr_sites\n";
SITETYPE: foreach my $k (keys(%comp)) {
	
	#collect info
	my ($a1,$a2) = split(/\t/,$k);
	if ($a1 =~ /\d/ && $a2 =~ /\d/) {
	
		if ($diploid) {
			foreach my $gt ($a1,$a2) {
				my ($gt1,$gt2) = split(/[\|\/]/,$gt);
				if ($gt1 != $gt2) {
					#this is a heterozygous diploid call - ignore the site
					next SITETYPE;
				}
			}
		}

		$siteCount += $comp{$k};

		if ($a1 ne $a2) {
			$diffCount += $comp{$k};

			if ($a2 eq "0") {
				$diffCountNonRefSample1 += $comp{$k};
			} elsif ($a1 eq "0") {
				$diffCountNonRefSample2 += $comp{$k};
			}
		}	
	}	

	#print
	print "$k\t$comp{$k}\n";
}

#output summary
my $subsPerSite = $diffCount / $siteCount;
print "\n#diffs\tsites\tper_site\n";
print "$diffCount\t$siteCount\t$subsPerSite\n";

my $prefix = "ref";
if ($countDerived) { $prefix = "ancestral" }

my $nonRefSubsPerSiteSample1 = $diffCountNonRefSample1 / $siteCount;
my $nonRefSubsPerSiteSample2 = $diffCountNonRefSample2 / $siteCount;
print "\n#non-$prefix:$inSamples[0]\tsiteCount\tper_site\n";
print "$diffCountNonRefSample1\t$siteCount\t$nonRefSubsPerSiteSample1\n";

print "\n#non-$prefix:$inSamples[1]\tsiteCount\tper_site\n";
print "$diffCountNonRefSample2\t$siteCount\t$nonRefSubsPerSiteSample2\n";

exit;

sub convertAlleleCode {
	#convert allele codes from a ref-centric to a ancestral-centric encoding
	my ($GT,$AA,$nrAlleles) = @_;

	if ($GT eq $AA) { return "0" }	#quick-and-dirty check which will capture the majority of sites
	if ($GT eq "." || $AA eq ".") { return "." }

	#enumerate the possible allele codes
	my @alleles = (0..$nrAlleles-1);
	
	#mapping function: ref-based allele code -> ancestral based allele code
	my %map = ();

	#put the ancestral allele at code "0"
	$map{$AA} = 0;

	#for all alleles with indicies smaller than AAindex, increment the index by one
	for (my $i = 0; $i < $AA; $i++) {
		$map{$i} = $i + 1;
	}

	#for all alleles with indicies bigger than AAindex, don't change anything
	for (my $i = $AA + 1; $i < $nrAlleles; $i++) {
        	$map{$i} = $i;
        }

	#return the mapped value
	return $map{$GT};
	

}

sub getArrayIndices {
	#takes two array refs: returns indicies in the second array for all values that are found in the first array
	my ($array1ref,$array2ref) = @_;
	my @array1 = @{$array1ref};
	my @array2 = @{$array2ref};

	my @idxs = ();

	my %seen;
	$seen{$_}++ for @array1;
	for (my $i = 0; $i < @array2; $i++) {
		if (defined($seen{$array2[$i]})) {
			push(@idxs,$i);
		}
    	}

	return @idxs;
}
