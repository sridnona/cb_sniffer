from array import array
from collections import Counter, defaultdict
import gzip
import io
import itertools
import os
import re
import pysam
from Bio.Align import PairwiseAligner
import logging as logger
import sys
import argparse
#print(pysam.__version__)
#0.14.1
#python3
#3.6.5


class GenomicPosition:

	def __init__(self, line):
		"""
		:param line:
		 for each variant holds genomics positions
		 and other informations
		:raises ValueError: if the line has fewer than 7 tab-separated
		 columns or start/stop aren't integers
		"""
		if not line.strip():
			raise ValueError("blank line")
		region = line.rstrip('\r\n').split('\t')
		if len(region) < 7:
			raise ValueError("expected at least 7 tab-separated columns, found {}".format(len(region)))
		self.chrm = region[0]
		try:
			self.start = int(region[1])
			self.end = int(region[2])
		except ValueError:
			raise ValueError("start and stop must be integers")
		self.ref = region[3]
		self.alt = region[4]
		self.gene = region[5]  # gene name
		self.event = region[6]  #
		# print(self, self.chrm, self.start, self.ref, self.alt,self.event)
		self.normalize()

	def normalize(self):
		"""
		converts the variant to a minimal representation used for counting reads
		(the original start/ref/alt are kept for the output files)

		accepted inputs:
		  SNP / multi-base  T/C, ATC/GGC   start = first base
		  dash indels       C/-            start = first deleted base
		                    -/A            start = base before the insertion
		  VCF-style indels  ACT/A, A/AC    start = anchor base (VCF POS)
		  complex           ATC/GG, ACCT/GCGGGAAA  unequal-length substitution,
		                    start = first base

		sets:
		  self.kind     'snp', 'mnp', 'ins', 'del', 'complex', or 'none' if
		                ref and alt are the same
		  self.pos      1-based position to pile up on
		  self.var_ref  ref bases without padding ('' for an insertion)
		  self.var_alt  alt bases without padding ('' for a deletion)
		"""
		ref = '' if self.ref == '-' else self.ref.upper()
		alt = '' if self.alt == '-' else self.alt.upper()
		pos = self.start
		vcf_style = '-' not in (self.ref, self.alt)
		if vcf_style:
			# a VCF indel happens right after its anchor base, so drop the anchor
			# first; then trim shared trailing and leading bases. This keeps the
			# caller's position (A/AA stays after the anchor) while extra padding
			# across a repeat (ACCCC/ACCC) is trimmed back to the first base
			if len(ref) != len(alt) and ref[:1] == alt[:1]:
				ref, alt = ref[1:], alt[1:]
				pos += 1
			while ref and alt and ref[-1] == alt[-1]:
				ref, alt = ref[:-1], alt[:-1]
			while ref and alt and ref[0] == alt[0]:
				ref, alt = ref[1:], alt[1:]
				pos += 1
		if ref and not alt:
			kind = 'del'
		elif alt and not ref:
			kind = 'ins'
			if vcf_style:
				pos -= 1  # pile up on the base before the inserted bases
		elif ref and len(ref) == len(alt):
			kind = 'snp' if len(ref) == 1 else 'mnp'
		elif ref:
			kind = 'complex'  # unequal-length substitution
		else:
			kind = 'none'  # ref == alt
		self.kind, self.pos, self.var_ref, self.var_alt = kind, pos, ref, alt

	def check_tsv(self):
		"""
		check a tsv row's alleles and 1-based inclusive coordinates. Not used for
		VCF records, whose end comes from pysam
		:raises ValueError: if an allele isn't '-' or bases, start is below 1, or
		 end doesn't match start and ref
		"""
		for name, allele in (('ref', self.ref), ('var', self.alt)):
			if allele != '-' and (not allele or set(allele.upper()) - set('ACGTN')):
				raise ValueError("invalid {} allele {!r}: expected - or a string of A, C, G, T or N".format(
					name, allele))
		if self.start < 1:
			raise ValueError("start must be at least 1 (coordinates are 1-based), found {}".format(self.start))
		if self.ref == '-':
			# start is the base before the insertion; a MAF gives the base after it as end
			if self.end not in (self.start, self.start + 1):
				raise ValueError("expected stop {} or {} for an insertion after base {}, found {}".format(
					self.start, self.start + 1, self.start, self.end))
			return
		expected = self.start + len(self.ref) - 1
		if self.end != expected:
			hint = ''
			if self.end == expected + 1:
				hint = ". The row looks 0-based (BED-like); start must be 1-based"
			raise ValueError("expected stop {} for start {} and a {}-base ref, found {}{}".format(
				expected, self.start, len(self.ref), self.end, hint))

	def classify(self):
		"""
		:return: 'snp', 'mnp', 'ins', 'del', 'complex' or 'none'
		"""
		return self.kind

	def read_allele(self, aln, baseq, idx=None, quals=None):
		"""
		bases a read carries across a snp/mnp
		:param idx: query index of each variant base in the read, from site_index()
		:param quals: base quality of each variant base (overlapping mates can lower these)
		:return: base string, or None if the read doesn't cover every base
		without a gap or any base is below baseq
		"""
		n = len(self.var_alt)
		if idx is None:
			idx = site_index(aln, self.pos - 1, n)
		q = idx[0]
		# every variant base must be aligned, at consecutive query positions
		# (no deletion, intron or insertion inside an mnp)
		if q is None or any(idx[i] != q + i for i in range(1, n)):
			return None
		if quals is None:
			quals = site_quals(aln, idx)
		if min(quals) < int(baseq):
			return None
		seq = aln.query_sequence
		return seq[q:q + n] if seq else None  # no stored sequence ('*')

	@classmethod
	def from_fields(cls, chrm, start, end, ref, alt, gene, event):
		return cls('\t'.join(str(f) for f in (chrm, start, end, ref, alt, gene, event)))

	@classmethod
	def good_barcodes(cls,f):
		"""

		:param f: good barcodes file, one per line, plain or gzipped
		:return: dict with good barcodes
		"""
		barc = {}
		with open_text(f) as barcodes:
			for line in barcodes:
				lines = line.strip()
				if lines:
					barc[lines] = 1
		return barc

	def count_barcodes(self, pile, bar, mapq=0, baseq=0, fasta=None, atac=False,
					   cell_tag='CB', umi_tag='UB'):
		"""

		:param pile: open pysam.AlignmentFile
		:param bar: good barcodes dict
		:param mapq: mapping quality
		:param baseq: base quality: snp/mnp reads with a variant base below it
		 are skipped; at indels and complex variants, bases below it are
		 ignored (see indel_reads())
		:param fasta: pysam.FastaFile, used to left-align indels and realign reads at them
		:param atac: scATAC mode: there are no UMIs, so each fragment (read
		 name) stands in for a UMI, and secondary and duplicate reads are
		 skipped as well as QC-fail ones (which are skipped in either mode)
		:param cell_tag, umi_tag: BAM tags holding the cell barcode and the UMI
		:return: two dicts 1) CB:UB barcodes of all counted reads, by read name
		2) dict with ref and alt CB:UB barcodes (CB:read name in atac mode)
		"""
		barUcodes = defaultdict(list)  # UB
		bar_count = {'ref': [], 'alt': []}  # UB
		logger.info("processing variant: {}\t{}\t{}\t{}\t{}\t{}\t{}".format(
			self.chrm,self.start, self.end, self.ref, self.alt, self.gene, self.event))
		mapq = int(mapq)

		def keep(aln):
			# cheap filters, remove reads before spending the time to look at the allele
			# An unmapped read can be placed at its mate's position, with no CIGAR
			if aln.is_unmapped or aln.mapping_quality < mapq:
				return False
			if aln.flag & (ATAC_SKIP_FLAGS if atac else SKIP_FLAGS):
				return False
			# only look at known good barcodes
			return (tag_value(aln, cell_tag) in bar and
					(atac or tag_value(aln, umi_tag) is not None))

		if self.kind in ('ins', 'del', 'complex'):
			ref = RefWindow(fasta, self.chrm, self.pos - 1, self.pos + len(self.var_ref))
			reads = self.indel_reads(pile, ref, keep, int(baseq))
		else:
			# in atac mode keep both mates where they overlap; they're one
			# fragment, and consensus_calling() drops it if they disagree
			reads = self.snp_reads(pile, baseq, keep, ignore_overlaps=not atac)
		for aln, allele in read_once(reads):
			ustring = tag_value(aln, cell_tag) + ':' + (
				aln.query_name if atac else tag_value(aln, umi_tag))
			barUcodes[aln.query_name].append(ustring)
			bar_count[allele].append(ustring)
		return barUcodes, bar_count

	def snp_reads(self, pile, baseq, keep, ignore_overlaps=True):
		"""
		:param keep: function, False for reads to skip before checking their allele
		:param ignore_overlaps: where read mates overlap, keep only one mate's
		 base, the way htslib's pileup does (see MateOverlap)
		:return: generator of (alignment, 'ref' or 'alt') for a snp/mnp
		reads with a third allele (or N, or part of an mnp) are neither ref nor alt

		Reads are fetched and each CIGAR is walked to the variant. This gives the
		same reads as a pileup, without stepping a pileup across every base from
		the leftmost read, which is slow where spliced reads span long introns.
		"""
		p0, n, baseq = self.pos - 1, len(self.var_ref), int(baseq)

		def calls(aln, idx, quals):
			allele = self.read_allele(aln, baseq, idx, quals)
			if allele == self.var_ref:
				yield aln, 'ref'
			elif allele == self.var_alt:
				yield aln, 'alt'

		waiting = {}  # read name -> first mate, until its mate arrives
		# the pileup was read at the first variant base only, so fetch reads
		# overlapping that base (mnp reads ending early fail in read_allele)
		for aln in pile.fetch(self.chrm, p0, p0 + 1):
			if aln.is_unmapped:  # pileup skips these
				continue
			pair = ignore_overlaps and MateOverlap.pairable(aln)
			kept = keep(aln)
			# keep() ran after the pileup, so a read it drops can still lower
			# its mate's qualities: hold on to it if it might pair
			if not kept and not pair:
				continue
			idx = site_index(aln, p0, n)
			if not pair:
				yield from calls(aln, idx, None)
				continue
			read = [aln, kept, idx, site_quals(aln, idx)]
			name = aln.query_name
			first = waiting.pop(name, None)
			if first is not None:
				# second mate: settle the overlap, then call both
				MateOverlap.tweak(first, read, p0, n)
				for a, k, i, q in (first, read):
					if k:
						yield from calls(a, i, q)
			elif MateOverlap.waits(aln):
				# first mate: wait, since its qualities may still change
				waiting[name] = read
			elif kept:
				# its mate started earlier but wasn't fetched here (or wasn't pairable)
				yield from calls(aln, idx, read[3])
		# mates that never turned up don't reach the site; call these as-is
		for a, k, i, q in waiting.values():
			if k:
				yield from calls(a, i, q)

	def indel_event(self):
		"""
		:return: the variant as (p, seq, ref_len), see left_align()
		"""
		if self.kind == 'del':
			return self.pos - 1, self.var_ref, len(self.var_ref)
		return self.pos, self.var_alt, 0

	def repeat_bounds(self, ref):
		"""
		:param ref: RefWindow around the variant
		:return: (variant, lo, hi) for an insertion, deletion or complex variant:
		 the variant as (p, seq, ref_len), left-aligned unless it's complex, and
		 the 0-based reference bases flanking the repeat it's in
		"""
		if self.kind == 'complex':
			p, seq, ref_len = self.pos - 1, self.var_alt, len(self.var_ref)
			return ((p, seq, ref_len),) + complex_span(p, ref_len, seq, ref)
		p, seq, ref_len = self.indel_event()
		variant = left_align(p, seq, ref) + (ref_len,)
		right = right_align(p, seq, ref_len, ref)[0]
		return variant, variant[0] - 1, right + ref_len

	def indel_reads(self, pile, ref, keep, baseq=0):
		"""
		:param ref: RefWindow around the variant. It's widened if the repeat
		 the variant is in runs up to its edge
		:param keep: function, False for reads to skip before checking their allele
		:param baseq: bases below this quality are ignored: a read with one in
		 the region the CIGAR is checked over is realigned, and they are
		 masked as N (which scores 0 against any base) when it is
		:return: generator of (alignment, 'ref' or 'alt') for an insertion,
		 deletion or complex variant

		Indel could be in a repeat, so we get all positions that it could be
		found by left- and right-aligning it. If the CIGAR is clean (across the site
		and FLANK bases on either side) then allele is called from the CIGAR
		(see indel_allele()). More complicated reads near the indel (soft-clipped 
		ending near it, mismatches or other indels near it) are then realigned to
		the ref and alt haplotypes to see which matches better (see Haplotypes).
		Reads that fit neither clearly better are not included in the counts.

		A complex variant (unequal-length substitution, eg ACCT/GCGGGAAA) can
		be aligned many ways: as mismatches plus an insertion or deletion, as
		a deletion plus an insertion, or soft-clipped, and the indels can be
		moved into repeats either side of it. So only reference reads are
		called from the CIGAR, if they match the reference across all the
		bases an alt read could be shifted over (see complex_span()), and
		every other read nearby is realigned.
		"""
		variant, lo, hi = self.repeat_bounds(ref)
		# very few variants are in a repeat this long. Only reads long enough to
		# span it can be called, but they need its real ends, and bases past them
		while ref.cut_short(lo, hi, REPEAT_MARGIN) and ref.widen():
			variant, lo, hi = self.repeat_bounds(ref)
		if ref.cut_short(lo, hi):
			warn("the repeat this variant is in runs past the reference sequence "
				 "loaded around it, so its reads may be missed or miscounted: "
				 "{}\t{}\t{}\t{}".format(self.chrm, self.start, self.ref, self.alt))
		p, seq, ref_len = variant
		# a deletion's seq is the bases it deletes, which the alt doesn't have
		haps = Haplotypes(ref, p, ref_len, '' if self.kind == 'del' else seq, lo, hi)
		# a read aligned just short of the repeat can still reach it with a soft clip
		reach = len(seq) + FLANK
		for aln in pile.fetch(self.chrm, max(0, lo - reach), hi + reach + 1):
			if not keep(aln):
				continue
			allele = indel_allele(aln, lo, hi, variant, ref, baseq)
			if self.kind == 'complex' and allele != 'ref':
				allele = REALIGN  # the CIGAR can only be trusted for ref reads
			if allele is REALIGN:
				allele = haps.allele(aln, baseq)
			if allele in ('ref', 'alt'):  # 'other' is a third allele: neither
				yield aln, allele

	def consensus_calling(self,total_barcodes, ub_counts, wt, wu, wc, matrix=None):
		"""

		:param total_barcodes: list of all the barcodes at variant pos
		:param ub_counts: ref/alt barcode counts
		:param wt: file handle to write vaf information for each variant
		:param wu: file handle to write CB:UB information for each variant
		:param wc: file handle to write CB information for each variant
		:param matrix: MatrixOutput to add this variant's cells to, if any
		:return: variant information

		"""
		uniqub_barcodes_raw = set()  # uni depth

		for val in total_barcodes.values():
			uniqub_barcodes_raw.update(val)
		# reads per CB:UB, counted once rather than per UMI
		ref_reads = Counter(ub_counts['ref'])
		alt_reads = Counter(ub_counts['alt'])
		# UB ====================================================================================================
		logger.info("Consensus calc variant: {}\t{}\t{}\t{}\t{}\t{}\t{}".format(
			self.chrm, self.start, self.end, self.ref, self.alt, self.gene, self.event))
		d = {}
		UBuniq_barcodes_raw = []
		# sorted so output order is the same on every run (set order varies per process)
		for utags in sorted(uniqub_barcodes_raw):
			unref = ref_reads[utags]
			unalt = alt_reads[utags]
			utotl = unref + unalt
			if unref and unalt:
				# reads disagree: call the UMI only if enough of them agree
				frac_alt = unalt / utotl
				if frac_alt >= UMI_CONSENSUS:
					un1ref, un1alt = 0, 1
				elif frac_alt <= 1 - UMI_CONSENSUS:
					un1ref, un1alt = 1, 0
				else:
					continue  # no consensus: the UMI is left out
			else:
				# uniq the ref UB barcode for vaf
				# if an UB is not seen in both ref and alt bin
				# meaning if a UB occurs more than once consider it only once
				# i.e if UB has 5 [alt] and 0[ref]
				# we would consider it 1[alt] and 0[ref]
				# (the UB file still gets the actual read counts, unref/unalt)
				un1ref = int(unref > 0)
				un1alt = int(unalt > 0)

			if un1alt:  # append only alt barcodes that have 1
				UBuniq_barcodes_raw.append(utags)

			ubtager = '{chrm}\t{st}\t{en}\t{ref}\t{alt}\t' \
					  '{type}\t{gene}\t{bar}\t{r}\t{v}\t{tot}\n'.format(
						chrm=self.chrm,
						st=self.start,
						en=self.end,
						ref=self.ref,
						alt=self.alt,
						type=self.event,
						gene=self.gene,
						bar=utags,
						r=unref,
						v=unalt, tot=utotl)
			# print(ubtager)
			wu.write(ubtager)

			# now work on CB barcodes
			# GGAAAGCCACCACGTG-2:GATGTCGCGC CB = GGAAAGCCACCACGTG-2 : UB = GATGTCGCGC
			if utags.split(':')[0] not in d:  # check if this already exists in dict(d)
				d[utags.split(':')[0]] = {'ref': un1ref, 'alt': un1alt}
			else:
				d[utags.split(':')[0]]['ref'] += un1ref
				d[utags.split(':')[0]]['alt'] += un1alt
		if matrix is not None:
			matrix.add(self, d)
		uni_alt = []
		tuni_alt = []
		CBuniq_barcodes_raw = []
		for i, v in sorted(d.items()):
			# print i,v['alt']
			if v['alt'] >= 1:
				CBuniq_barcodes_raw.append(i)
			uni_alt.append(v['alt'])
			tot1 = v['alt'] + v['ref']
			tuni_alt.append(tot1)
			cbtager = '{chrm}\t{st}\t{en}\t{ref}\t{alt}\t' \
					  '{type}\t{gene}\t{bar}\t{ref1}\t{alt1}\t{tot}\n'.format(
						chrm=self.chrm,
						st=self.start,
						en=self.end,
						ref=self.ref,
						alt=self.alt,
						type=self.event,
						gene=self.gene,
						bar=i,
						alt1=v['alt'],
						ref1=v['ref'],
						tot=tot1)
			# print(cbtager)
			wc.write(cbtager)

		Uuni_alt_c = sum(uni_alt)
		tUuni_alt_c = sum(tuni_alt)  # total
		UBfin_umi = ','.join(UBuniq_barcodes_raw)
		CBfin_umi = ','.join(CBuniq_barcodes_raw)

		try:
			uvU = round(float(Uuni_alt_c) / float(tUuni_alt_c), 2)  # uni vaf
		except ZeroDivisionError:
			uvU = float(0.0)

		snp = '{chrm}\t{st}\t{en}\t{ref}\t{alt}\t{type}\t{gene}' \
			  '\t{Uunidepth}\t{Uunc}\t{Uuvaf}\t{umi}\t{Uumi}\n'.format(
				chrm=self.chrm,
				st=self.start,
				en=self.end,
				ref=self.ref,
				alt=self.alt,
				type=self.event,
				gene=self.gene,
				Uunidepth=tUuni_alt_c,
				Uumi=UBfin_umi,
				Uuvaf=uvU,
				umi=CBfin_umi,
				Uunc=Uuni_alt_c)
		# print(snp)
		wt.write(snp)
		logger.info("completed processing variant: {}\t{}\t{}\t{}\t{}\t{}\t{}".format(
			self.chrm, self.start, self.end, self.ref, self.alt, self.gene, self.event))
		return snp


# most reference bases loaded either side of a variant. A limit is needed as
# realigning a read that spans a repeat takes time and memory that grow with the
# square of the repeat's length
MAX_PAD = 8000
# the window is widened if the repeat ends within this many bases of its edge,
# since reads are matched to the bases past the repeat too
REPEAT_MARGIN = 100
# reads longer than this are from a long-read sequencer. Illumina's longest are
# 300 bases, or just under 600 if overlapping mates were merged into one read
SHORT_READ_MAX = 600
# in long-read BAMs, warn about indels in homopolymers of at least this many bases.
# In ONT data, about 17% of UMIs appear to have a 1-base deletion in a run of 5,
# and about 40% in runs of 6 or more
HOMOPOLYMER_WARN = 5


class RefWindow:
	"""reference bases around a variant, using 0-based coordinates"""

	def __init__(self, fasta, chrm, start, end, pad=1000):
		self.fasta, self.chrm = fasta, chrm
		self.center = start, end
		self.contig_end = fasta.get_reference_length(chrm)
		self.load(pad)

	def load(self, pad):
		"""read the reference from pad bases before the variant to pad after it"""
		start, end = self.center
		self.pad = pad
		self.start = max(0, start - pad)
		self.seq = self.fasta.fetch(self.chrm, self.start, end + pad).upper()
		self.end = self.start + len(self.seq)

	def widen(self):
		"""
		double the bases loaded either side of the variant, up to MAX_PAD
		:return: False if it's already that wide, so nothing changed
		"""
		if self.pad >= MAX_PAD:
			return False
		self.load(min(2 * self.pad, MAX_PAD))
		return True

	def base(self, i):
		i -= self.start
		return self.seq[i] if 0 <= i < len(self.seq) else None

	def bases(self, i, n):
		""":return: n bases from i, leaving out any that are outside the window"""
		# clamped: a negative index would wrap around to the window's other end
		return self.seq[max(0, i - self.start):max(0, i - self.start + n)]

	def cut_short(self, lo, hi, margin=0):
		"""
		:param lo, hi: 0-based reference bases flanking the repeat a variant is
		 in, from left_align() and right_align(), or complex_span()
		:param margin: also True if either is within this many bases of the edge
		:return: True if either was stopped by the edge of the window, so the
		 repeat may carry on past it. The end of the contig doesn't count
		"""
		return ((lo - margin <= self.start and self.start > 0) or
				(hi + margin >= self.end - 1 and self.end < self.contig_end))


def left_align(p, seq, ref):
	"""
	shift an indel left as far as it stays equivalent
	:param p: 0-based first reference base the indel affects: the first deleted
	 base for a deletion, the base after the inserted bases for an insertion
	:param seq: deleted or inserted bases
	:param ref: RefWindow
	:return: (p, seq) after shifting
	"""
	while seq and ref.base(p - 1) == seq[-1]:
		seq = seq[-1] + seq[:-1]
		p -= 1
	return p, seq


def right_align(p, seq, ref_len, ref):
	"""
	shift an indel right as far as it stays equivalent
	:param ref_len: len(seq) for a deletion, 0 for an insertion
	:return: (p, seq) after shifting, see left_align()
	"""
	while seq and ref.base(p + ref_len) == seq[0]:
		seq = seq[1:] + seq[0]
		p += 1
	return p, seq


def complex_span(p, n, seq, ref):
	"""
	the reference bases a read must match, with no indel, to be a ref read at
	a complex variant. An aligner can write the alt as indels moved away from
	the substitution, into repeats either side of it (eg T>GG at the last T of
	TTTTGGGG as a T deleted at the start of the T run and GG inserted after
	the G run), leaving the bases at the substitution looking like ref.
	So the span is widened until its reference bases can't be found in the
	alt haplotype nearby: then a read with them isn't an alt read, however
	it's aligned. It's widened on both sides, then trimmed back on each.
	:param p: 0-based first reference base replaced
	:param n: number of reference bases replaced
	:param seq: bases in their place
	:param ref: RefWindow
	:return: (lo, hi), 0-based first and last base of the span, at least the
	 bases either side of the substitution. Stops at the RefWindow's edges
	"""
	# a read anchored outside the repeats is shifted against the alt by at
	# most the event size: copies of the span further away don't count
	slack = n + len(seq) + FLANK

	def in_alt(lo, hi):
		lo = max(lo, ref.start)  # p is the first base of the contig
		a, b = max(ref.start, lo - slack), min(ref.end, hi + 1 + slack)
		alt = ref.bases(a, p - a) + seq + ref.bases(p + n, b - p - n)
		return ref.bases(lo, hi + 1 - lo) in alt

	lo, hi = p - 1, p + n
	while in_alt(lo, hi) and (lo > ref.start or hi < ref.end - 1):
		if lo > ref.start:
			lo -= 1
		if hi < ref.end - 1:
			hi += 1
	while lo < p - 1 and not in_alt(lo + 1, hi):
		lo += 1
	while hi > p + n and not in_alt(lo, hi - 1):
		hi -= 1
	return lo, hi


# CIGAR op codes, as pysam gives them in cigartuples
CMATCH, CINS, CDEL, CREF_SKIP, CSOFT_CLIP, CHARD_CLIP, CPAD, CEQUAL, CDIFF = range(9)
ALIGNED_OPS = (CMATCH, CEQUAL, CDIFF)  # M = X: a read base on a reference base
QUERY_ONLY_OPS = (CINS, CSOFT_CLIP)  # I S: read bases only
REF_ONLY_OPS = (CDEL, CREF_SKIP)  # D N: reference bases only
NO_STEP_OPS = (CHARD_CLIP, CPAD)  # H P: neither


def cigar_ops(cigar, ref_start):
	"""
	step through a CIGAR one op at a time, keeping track of where each op
	starts on the reference and in the read, so the rules for which ops
	consume reference and which consume read bases live in one place
	:param cigar: pysam cigartuples, a list of (op, length)
	:param ref_start: 0-based reference position of the read's first aligned
	 base (aln.reference_start)
	:yield: (op, length, ref_pos, query_pos) for each op, where ref_pos is the
	 0-based reference position the op starts at and query_pos is the index
	 of its first base in aln.query_sequence (which includes soft clips, but
	 not hard clips). After the last op, ref_pos would be aln.reference_end
	"""
	ref_pos, query_pos = ref_start, 0
	for op, length in cigar:
		yield op, length, ref_pos, query_pos
		if op in ALIGNED_OPS:
			ref_pos += length
			query_pos += length
		elif op in QUERY_ONLY_OPS:
			query_pos += length
		elif op in REF_ONLY_OPS:
			ref_pos += length
		# H and P move neither


# a read's CIGAR is trusted at an indel only if it's aligned, with no clip,
# splice or mismatch, across the repeat, and this many bases further on any
# side where the alignment stops at a clip or splice
FLANK = 5
# realignment scores, BWA-MEM's defaults: a gap of k bases costs
# GAP_OPEN + k * GAP_EXTEND
MATCH, MISMATCH, GAP_OPEN, GAP_EXTEND = 1, -4, 6, 1
# a realigned read must score this much better against one haplotype than
# the other to be called
MIN_MARGIN = 3
# returned by indel_allele() for reads that need realigning
REALIGN = object()


def indel_allele(aln, lo, hi, variant, ref, baseq=0):
	"""
	call a read from its CIGAR, if the CIGAR can be trusted
	:param aln: pysam.AlignedSegment
	:param lo, hi: 0-based reference bases flanking the repeat the indel is in
	:param variant: left-aligned (p, seq, ref_len) of the variant
	:param ref: RefWindow
	:param baseq: a base below this quality in the flanked region (aligned
	 or inserted) is treated like a mismatch: the read is realigned
	:return: if the read is aligned with no clip, splice or mismatch across
	 [lo, hi], reaching FLANK bases further on any side where the alignment
	 stops at a clip or splice: 'ref' if it has no indel there, 'alt' if its
	 only indel there is the variant, None if its only indel is something else.
	 None if it's spliced across the repeat. Otherwise REALIGN
	"""
	query = aln.query_sequence
	if query is None:
		return None
	quals = low_quals(aln, baseq)
	# the repeat plus FLANK bases either side: the region checked for
	# mismatches and indels, and that a run ending at a clip must reach
	flank_lo, flank_hi = lo - FLANK, hi + FLANK

	# The CIGAR is split into runs: stretches of alignment (M = X D) with no
	# clip or splice inside. Each run is stored as
	# (start, end, clip_before, clip_after): its first reference base, the
	# reference base after its last, and whether it starts or ends at a
	# clip or splice (rather than at the end of the read)
	runs = []
	run_start = None  # start of the run in progress, None between runs
	run_clip_before = False  # does the run in progress start at a clip?
	after_clip = False  # has a clip or splice been seen yet?
	# does an aligned base in the flanked region differ from ref, or any
	# base there (aligned or inserted) fall below baseq?
	untrusted = False
	# indels in the flanked region, as (ref_pos, bases, ref_len): ref_pos is
	# the first deleted base, or the base after the inserted ones; ref_len is
	# the number of deleted bases, 0 for an insertion
	indels = []

	for op, length, ref_pos, query_pos in cigar_ops(aln.cigartuples, aln.reference_start):
		if (op in ALIGNED_OPS or op == CDEL) and run_start is None:
			run_start, run_clip_before = ref_pos, after_clip
		if op in ALIGNED_OPS:
			# compare each aligned base inside the flanked region to the reference
			for pos in range(max(ref_pos, flank_lo), min(ref_pos + length, flank_hi + 1)):
				i = query_pos + pos - ref_pos
				if query[i] != ref.base(pos) or (quals and quals[i] < baseq):
					untrusted = True
		elif op == CINS:
			if flank_lo < ref_pos <= flank_hi:
				if quals and min(quals[query_pos:query_pos + length]) < baseq:
					untrusted = True
				indels.append((ref_pos, query[query_pos:query_pos + length], 0))
		elif op == CDEL:
			if ref_pos <= flank_hi and ref_pos + length > flank_lo:
				indels.append((ref_pos, ref.bases(ref_pos, length), length))
		elif op in (CREF_SKIP, CSOFT_CLIP, CHARD_CLIP):
			if op == CREF_SKIP and ref_pos <= hi and ref_pos + length > lo:
				return None  # spliced across the repeat
			# a clip or splice ends the run in progress
			if run_start is not None:
				runs.append((run_start, ref_pos, run_clip_before, True))
			run_start, after_clip = None, True
	if run_start is not None:
		# the last run ends at the end of the read, not at a clip
		runs.append((run_start, aln.reference_end, run_clip_before, False))

	# one run must span the repeat, and FLANK bases more on any side where
	# it stops at a clip or splice (a read ending there can't be trusted)
	covered = any(start <= (flank_lo if clip_before else lo) and
				  end > (flank_hi if clip_after else hi)
				  for start, end, clip_before, clip_after in runs)
	if not covered or untrusted or len(indels) > 1:
		return REALIGN
	if not indels:
		return 'ref'
	read_pos, read_seq, read_ref_len = indels[0]
	if read_ref_len:  # deletion: does it delete a base in the repeat?
		in_repeat = read_pos <= hi and read_pos + read_ref_len > lo
	else:  # insertion: is it between two bases of [lo, hi]?
		in_repeat = lo < read_pos <= hi
	if not in_repeat:
		return REALIGN  # an indel next to the repeat, not in it
	var_pos, var_seq, var_ref_len = variant
	if read_ref_len != var_ref_len or len(read_seq) != len(var_seq):
		return None  # different type or length
	# the same indel, once both are shifted as far left as they go
	return 'alt' if left_align(read_pos, read_seq, ref) == (var_pos, var_seq) else None


# Smith-Waterman with the scores above. Biopython counts the first gap base in
# the open score, so a gap of k bases costs GAP_OPEN + k * GAP_EXTEND as above
ALIGNER = PairwiseAligner(mode='local', match_score=MATCH, mismatch_score=MISMATCH,
						  open_gap_score=-(GAP_OPEN + GAP_EXTEND), extend_gap_score=-GAP_EXTEND)
ALIGNER.wildcard = 'N'


def low_quals(aln, baseq):
	"""
	:return: the read's base qualities, if baseq is set and the read has any
	 base below it; otherwise None (also if it stores no qualities, '*')
	"""
	if baseq <= 0:
		return None
	quals = aln.query_qualities  # read once: pysam copies the array on each access
	if quals is None or min(quals) >= baseq:
		return None
	return quals


def mask_low_quality(seq, quals, baseq):
	""":return: seq with each base below baseq quality replaced by N"""
	return ''.join('N' if q < baseq else b for b, q in zip(seq, quals))


def local_score(q, t):
	"""
	:return: best local (Smith-Waterman, affine gap) alignment score of
	 sequences q and t. N matches anything with score 0
	"""
	if not q or not t:
		return 0  # Biopython rejects empty sequences
	return int(ALIGNER.score(q, t))


class Haplotypes:
	"""
	ref and alt sequence around an indel or complex variant, to realign
	reads whose CIGAR can't be trusted (see indel_allele())
	"""

	def __init__(self, ref, pos, ref_len, ins, lo, hi):
		"""
		the alt haplotype replaces the ref_len reference bases from pos with ins
		:param ref: RefWindow
		:param pos: 0-based first reference base the variant affects (for an
		 indel, left-aligned as in left_align())
		:param ref_len: number of reference bases replaced (0 for an insertion)
		:param ins: bases in their place ('' for a deletion)
		:param lo, hi: 0-based reference bases flanking the repeat the variant is in
		"""
		self.pos, self.ref_len, self.ins = pos, ref_len, ins
		self.lo, self.hi = lo, hi
		size = max(ref_len, len(ins))
		self.trim = size + 20  # query bases kept either side of the repeat
		self.band = size + 10  # extra reference bases either side of them
		pad = self.trim + self.band + 10
		# both haplotypes cover reference bases [start, end), with the
		# variant applied to the alt one
		self.start = max(ref.start, lo - pad)
		self.end = min(ref.end, hi + 1 + pad)
		self.ref = ref.bases(self.start, self.end - self.start)
		self.alt = (ref.bases(self.start, self.pos - self.start) + self.ins +
					ref.bases(self.pos + self.ref_len, self.end - self.pos - self.ref_len))

	def alt_index(self, ref_pos):
		""":return: index in self.alt of 0-based reference base ref_pos"""
		if ref_pos < self.pos:  # before the variant: same as in self.ref
			return ref_pos - self.start
		if ref_pos >= self.pos + self.ref_len:  # after it: shifted by the size change
			return ref_pos - self.start - self.ref_len + len(self.ins)
		return self.pos - self.start  # a deleted base: where it would have been

	def allele(self, aln, baseq=0):
		"""
		realign the part of a read near the indel to both haplotypes
		:param aln: pysam.AlignedSegment
		:param baseq: bases below this quality are masked as N, so they count
		 for neither haplotype (and fail the check for the bases a read must carry)
		:return: 'ref' or 'alt' if it scores at least MIN_MARGIN better against
		 that haplotype, and matches it across the repeat (see below). 'other'
		 if it scores better against one but doesn't match it there: a third
		 allele, such as a different indel. Otherwise None
		"""
		query = aln.query_sequence
		if query is None:
			return None
		# Pair each query base with the reference position it sits at, as
		# (query_idx, ref_pos). Inserted bases take the position of the next
		# aligned base. Soft-clipped bases aren't aligned, but are placed as if
		# the alignment carried on through them, since a clip near an indel
		# often holds the indel's bases. Deleted bases have no query base, so
		# don't appear. A splice starts a new segment, since the bases either
		# side of it are far apart on the reference
		segments = [[]]
		seen_aligned = False  # tells a leading soft clip from a trailing one
		for op, length, ref_pos, query_pos in cigar_ops(aln.cigartuples, aln.reference_start):
			if op in ALIGNED_OPS:
				segments[-1].extend((query_pos + i, ref_pos + i) for i in range(length))
				seen_aligned = True
			elif op == CINS:
				segments[-1].extend((query_pos + i, ref_pos) for i in range(length))
			elif op == CREF_SKIP:
				segments.append([])
			elif op == CSOFT_CLIP:
				# a leading clip ends just before the first aligned base, a
				# trailing one starts just after the last
				clip_start = ref_pos if seen_aligned else ref_pos - length
				segments[-1].extend((query_pos + i, clip_start + i) for i in range(length))

		# the segment that overlaps the repeat
		near = [seg for seg in segments
				if seg and seg[0][1] <= self.hi and seg[-1][1] >= self.lo]
		if len(near) != 1:
			return None  # doesn't reach the repeat, or is spliced next to it
		# keep only the query bases within trim of the repeat, so the rest of a
		# long read doesn't swamp the score
		kept = [(query_idx, ref_pos) for query_idx, ref_pos in near[0]
				if self.lo - self.trim <= ref_pos <= self.hi + self.trim]
		if not kept:
			return None  # deletes the whole stretch
		part_start, part_end = kept[0][0], kept[-1][0] + 1
		read_part = query[part_start:part_end]
		quals = low_quals(aln, baseq)
		if quals:
			read_part = mask_low_quality(read_part, quals[part_start:part_end], baseq)
		# the reference window to align it to: the bases it covers (and always
		# the whole repeat) plus band bases of slack each side, as reference
		# positions [win_start, win_end]
		win_start = max(self.start, min(kept[0][1], self.lo + 1) - self.band)
		win_end = min(self.end - 1, max(kept[-1][1], self.hi) + self.band)
		alt_window = self.alt[self.alt_index(win_start):self.alt_index(win_end) + 1]
		ref_window = self.ref[win_start - self.start:win_end - self.start + 1]
		margin = local_score(read_part, alt_window) - local_score(read_part, ref_window)
		# A read that scores closer to one haplotype can still be a third
		# allele: a different indel, or different inserted bases. So if it
		# covers the repeat and its flanking bases (lo..hi), it must have no
		# indel against that haplotype there, and must carry any inserted
		# bases. Other mismatches are ignored, as they are next to an SNV
		if margin >= MIN_MARGIN:
			alt_start = self.alt_index(win_start)
			lo_at, hi_at = self.alt_index(self.lo) - alt_start, self.alt_index(self.hi) - alt_start
			if not self.ins:  # a deletion: no bases to carry
				check = ()
			elif self.ref_len:  # a complex variant: its replacement bases
				ins_at = self.pos - self.start - alt_start
				check = range(ins_at, ins_at + len(self.ins))
			else:
				# An insertion in a repeat could be placed anywhere along it,
				# so its bases are every alt base between lo and hi: checking
				# only the left-aligned copy would miss a read with an extra
				# copy of the base after the repeat
				check = range(lo_at + 1, hi_at)
			third = differs_across(read_part, alt_window, lo_at, hi_at, check)
			return 'other' if third else 'alt'
		if margin <= -MIN_MARGIN:
			# a complex variant's ref read must carry the replaced bases. For
			# an indel no base is checked: any base in the repeat could be the
			# one it adds or removes, so a mismatch there isn't the variant
			replaced_at = self.pos - win_start  # replaced bases, in ref_window
			check = range(replaced_at, replaced_at + self.ref_len) if self.ref_len and self.ins else ()
			third = differs_across(read_part, ref_window, self.lo - win_start, self.hi - win_start, check)
			return 'other' if third else 'ref'
		return None


def differs_across(read, hap, span_start, span_end, check):
	"""
	is a read that scores closer to a haplotype a third allele?
	:param read, hap: read and haplotype sequences
	:param span_start, span_end: indexes in hap of the bases flanking the
	 repeat (lo, hi)
	:param check: indexes in hap, inside the span, of bases the read must match
	:return: True if the best local alignment of read to hap covers
	 span_start..span_end, and has a gap there or a different base (or N) at
	 one of the check bases. False if it doesn't reach both ends of the span
	 (a read that stops inside a repeat can't show which indel it has)
	"""
	aln = ALIGNER.align(hap, read)[0]
	blocks = list(zip(*aln.aligned))  # ((hap_start, hap_end), (read_start, read_end)), gapless
	if blocks[0][0][0] > span_start or blocks[-1][0][1] <= span_end:
		return False
	for (hap_start, hap_end), (read_start, _) in blocks:
		if hap_start <= span_start and hap_end > span_end:
			return any(hap[i] != read[read_start + i - hap_start] for i in check)
	return True  # the span is split across blocks: a gap inside it


def site_index(aln, start, n_bases):
	"""
	:param start: 0-based reference position of the first variant base
	:param n_bases: number of variant bases
	:return: list of the query index aligned to each of the n_bases reference
	positions, None where the read has no base there (deletion, intron, or
	the read doesn't reach it)
	"""
	query_idx = [None] * n_bases
	end = start + n_bases  # reference position after the last variant base
	for op, length, ref_pos, query_pos in cigar_ops(aln.cigartuples, aln.reference_start):
		if ref_pos >= end:  # past the variant; the rest of the CIGAR can't matter
			break
		if op in ALIGNED_OPS:
			# the variant bases this op covers, if any
			for pos in range(max(ref_pos, start), min(ref_pos + length, end)):
				query_idx[pos - start] = query_pos + pos - ref_pos
	return query_idx


def site_quals(aln, idx):
	"""
	:return: base quality at each query index in idx (None where idx is None)
	"""
	quals = aln.query_qualities  # read once: pysam copies the array on each access
	if quals is None:  # no qualities stored ('*'); htslib holds these as 255
		return [None if i is None else 255 for i in idx]
	return [None if i is None else quals[i] for i in idx]


class _CigarCursor:
	"""
	Steps through the aligned (M/=/X) bases of a CIGAR. A port of htslib's
	cigar_iref2iseq_set() and cigar_iref2iseq_next() (sam.c), so MateOverlap
	visits the same bases in the same order.

	set() and next() return 0 on an aligned base, -1 once past the end of
	the read, -2 on an unknown CIGAR op. iref is relative to the read's
	start, so callers add reference_start to compare mates.

	The field names are htslib's, to make it easy to check against sam.c.
	Unlike cigar_ops(), it moves one base at a time and can stop in the
	middle of an op, which is what the mate overlap walk needs.
	"""
	def __init__(self, cigar):
		self.cigar = cigar
		self.ci = 0     # index of the current CIGAR op
		self.icig = 0   # how many bases into that op the cursor is
		self.iseq = 0   # query index of the current base
		self.iref = 0   # reference offset of the current base from the read's start

	def set(self, offset):
		"""move to the first aligned base at or after reference offset `offset`"""
		if offset < 0:
			return -1
		self.icig = self.iseq = self.iref = 0
		cigar = self.cigar
		# offset counts down the reference bases still to step over
		while self.ci < len(cigar):
			op, length = cigar[self.ci]
			if op in ALIGNED_OPS:
				offset -= length
				if offset < 0:  # the target is inside this op: stop there
					self.icig = length + offset
					self.iseq += self.icig
					self.iref += self.icig
					return 0
				self.iseq += length
				self.iref += length
			elif op in QUERY_ONLY_OPS:
				self.iseq += length
			elif op in REF_ONLY_OPS:
				# a target inside a deletion or intron moves to the first
				# aligned base after it
				offset = max(offset - length, 0)
				self.iref += length
			elif op not in NO_STEP_OPS:
				return -2
			self.ci += 1
			self.icig = 0
		self.iseq = -1
		return -1

	def next(self):
		"""move to the next aligned base"""
		cigar = self.cigar
		while self.ci < len(cigar):
			op, length = cigar[self.ci]
			if op in ALIGNED_OPS:
				if self.icig < length - 1:  # another base left in this op
					self.iseq += 1
					self.icig += 1
					self.iref += 1
					return 0
				# at the op's last base: step past the rest of it below
			elif op in REF_ONLY_OPS:
				self.iref += length
			elif op in QUERY_ONLY_OPS:
				self.iseq += length
			elif op not in NO_STEP_OPS:
				return -2
			# on to the next op. iseq/iref still point at the last aligned
			# base: skipped ops (I S D N) add their whole length, and the
			# += 1 on entering the next aligned op steps off that base onto
			# the op's first one (icig -1 -> 0)
			self.ci += 1
			self.icig = -1
		self.iseq = self.iref = -1
		return -1

	def after_deletion(self):
		"""did the cursor just step over a deletion (htslib's catch-up check)"""
		return self.ci > 0 and self.cigar[self.ci - 1][0] == CDEL


class MateOverlap:
	"""
	Where the two mates of a pair overlap, htslib's pileup (ignore_overlaps)
	keeps only one of them at each base, by changing base qualities: if the
	bases agree, one mate gets the sum of both qualities (at most 200) and
	the other gets 0; if they disagree, the better one keeps 80% of its
	quality and the other gets 0. This repeats that for reads from fetch(),
	following overlap_push() and tweak_overlap_quality() in htslib's sam.c,
	so counts don't change from when cb_sniffer used a pileup.

	A read is [alignment, kept, site_index(), site_quals()]; only the
	qualities at the variant are needed, so only those are changed.
	"""
	@staticmethod
	def pairable(aln):
		"""can the read be paired with its mate (htslib overlap_push())"""
		f = aln.flag
		if f & 0x8 or not f & 0x2:  # mate unmapped, or not a proper pair
			return False
		if aln.next_reference_id >= 0 and aln.reference_id != aln.next_reference_id:
			return False
		end = aln.reference_start + aln.reference_length
		return not (abs(aln.template_length) >= 2 * aln.query_length
					and aln.next_reference_start >= end)

	@staticmethod
	def waits(aln):
		"""
		is the read's mate still to come: htslib only stores the read whose
		mate starts at or after it; the later mate then finds it by name
		"""
		mpos = aln.next_reference_start
		return mpos >= aln.reference_start or (aln.flag & 0x1 and mpos == -1)

	@staticmethod
	def first_keeps(name):
		"""
		which mate keeps the base when both agree, or tie on quality:
		htslib picks by a hash of the read name
		"""
		M = 0xffffffff
		s = name.encode()
		h = s[0] if s else 0
		if h:
			for c in s[1:]:
				h = (h * 31 + c) & M
		h = (h + (~(h << 15) & M)) & M
		h ^= h >> 10
		h = (h + (h << 3)) & M
		h ^= h >> 6
		h = (h + (~(h << 11) & M)) & M
		h ^= h >> 16
		return h & 1

	@staticmethod
	def tweak(mate_a, mate_b, start, n_bases):
		"""
		:param mate_a: the earlier read of the pair (changed in place)
		:param mate_b: the later one (changed in place)
		:param start: 0-based reference position of the first variant base
		:param n_bases: number of variant bases
		"""
		a_aln, a_kept, a_idx, a_quals = mate_a
		b_aln, b_kept, b_idx, b_quals = mate_b
		# only qualities at the site matter, and only for reads keep() passed
		a_counted = a_kept and any(i is not None for i in a_idx)
		b_counted = b_kept and any(i is not None for i in b_idx)
		if not a_counted and not b_counted:
			return  # neither is counted here
		a_wins_ties = MateOverlap.first_keeps(a_aln.query_name)
		# the stretch where the mates can overlap, up to the last variant base
		overlap_start, last_base = b_aln.reference_start, start + n_bases - 1
		gapped = (MateOverlap._gap(a_aln.cigartuples, a_aln.reference_start, overlap_start, last_base) or
				  MateOverlap._gap(b_aln.cigartuples, b_aln.reference_start, overlap_start, last_base))
		if not gapped:
			# with no deletion or intron between the start of the overlap and
			# the variant, both mates step through it together, so each base
			# is compared to the other mate's base at the same position
			if b_aln.reference_start >= a_aln.reference_end:
				return  # mates don't overlap
			a_seq, b_seq = a_aln.query_sequence, b_aln.query_sequence
			for i in range(n_bases):
				a_qi, b_qi = a_idx[i], b_idx[i]  # query index of variant base i
				if a_qi is not None and b_qi is not None:
					a_quals[i], b_quals[i] = MateOverlap._resolve(
						a_seq[a_qi] == b_seq[b_qi], a_quals[i], b_quals[i], a_wins_ties)
			return
		# otherwise a deletion shifts which bases htslib compares, and can
		# lower bases not covered by the other mate: walk it as htslib does
		MateOverlap._tweak_walk(mate_a, mate_b, start, n_bases, a_wins_ties)

	@staticmethod
	def _gap(cigar, ref_start, lo, hi):
		"""
		:param cigar, ref_start: the read's cigartuples and reference_start
		:return: does the read have a deletion or intron touching reference
		 positions lo..hi
		"""
		for op, length, ref_pos, _ in cigar_ops(cigar, ref_start):
			if ref_pos > hi:
				return False
			if op in REF_ONLY_OPS and ref_pos + length > lo:
				return True
		return False

	@staticmethod
	def _resolve(same, qual_a, qual_b, a_wins_ties):
		"""new qualities (a, b) for one base covered by both mates"""
		if same:  # agreement adds confidence, but only one mate counts it
			qual = min(qual_a + qual_b, 200)
			return (qual, 0) if a_wins_ties else (0, qual)
		# bases disagree: trust the better one, at reduced quality
		if qual_a > qual_b:
			return int(0.8 * qual_a), 0
		if qual_a < qual_b:
			return 0, int(0.8 * qual_b)
		return (int(0.8 * qual_a), 0) if a_wins_ties else (0, int(0.8 * qual_b))

	@staticmethod
	def _tweak_walk(mate_a, mate_b, start, n_bases, a_wins_ties):
		"""tweak_overlap_quality() for mates with deletions or introns"""
		a_aln, _, a_idx, a_site_quals = mate_a
		b_aln, _, b_idx, b_site_quals = mate_b
		a_start, b_start = a_aln.reference_start, b_aln.reference_start
		a_seq, b_seq = a_aln.query_sequence, b_aln.query_sequence
		a_len, b_len = a_aln.query_length, b_aln.query_length
		last_base = start + n_bases - 1
		# qualities at the variant bases, keyed by query index, so they can be
		# looked up as the cursors pass them
		a_quals = {i: q for i, q in zip(a_idx, a_site_quals) if i is not None}
		b_quals = {i: q for i, q in zip(b_idx, b_site_quals) if i is not None}

		def lowered(qual, keeps):
			"""a base across the other mate's deletion: 80% if it keeps the base, else 0"""
			return int(0.8 * qual) if keeps else 0

		# Step both reads base by base from where b starts. next_ref is the
		# next reference position to compare, and neither cursor goes back.
		# a_status / b_status are the cursors' return codes: 0 while on an
		# aligned base, negative once off the end of the read
		cur_a, cur_b = _CigarCursor(a_aln.cigartuples), _CigarCursor(b_aln.cigartuples)
		next_ref = b_start
		a_status = cur_a.set(next_ref - a_start)
		if a_status < 0:
			return
		b_status = cur_b.set(0)
		if b_status < 0:
			return
		while True:
			# bring each cursor up to next_ref
			while a_status >= 0 and cur_a.iref >= 0 and cur_a.iref < next_ref - a_start:
				a_status = cur_a.next()
			if a_status < 0:
				break
			while b_status >= 0 and cur_b.iref >= 0 and cur_b.iref < next_ref - b_start:
				b_status = cur_b.next()
			if b_status < 0:
				break
			# where each cursor is, as a reference position
			a_ref, b_ref = cur_a.iref + a_start, cur_b.iref + b_start
			if min(a_ref, b_ref) > last_base:
				break  # past the variant, nothing more there can change
			next_ref = max(next_ref, a_ref, b_ref) + 1
			if a_ref != b_ref:
				# the mates landed on different positions: one skipped a gap
				if a_ref < b_ref and cur_b.after_deletion():
					# deletion in b: lower a's bases across it
					while True:
						if cur_a.iseq in a_quals:
							a_quals[cur_a.iseq] = lowered(a_quals[cur_a.iseq], a_wins_ties)
						a_status = cur_a.next()
						if a_status < 0 or cur_a.iref + a_start >= b_ref:
							break
					if a_status < 0:
						break
				elif cur_a.after_deletion():
					# deletion in a: lower b's bases across it
					while True:
						if cur_b.iseq in b_quals:
							b_quals[cur_b.iseq] = lowered(b_quals[cur_b.iseq], not a_wins_ties)
						b_status = cur_b.next()
						if b_status < 0 or cur_b.iref + b_start >= a_ref:
							break
					if b_status < 0:
						break
				else:
					continue  # eg an intron, htslib skips these
			if cur_a.iseq > a_len or cur_b.iseq > b_len:
				break
			# both on the same position: resolve it, if it's a variant base
			# (other bases' qualities are left alone, as they aren't used)
			a_qi, b_qi = cur_a.iseq, cur_b.iseq
			if a_qi in a_quals or b_qi in b_quals:
				qual_a = a_quals.get(a_qi, _full_qual(a_aln, a_qi))
				qual_b = b_quals.get(b_qi, _full_qual(b_aln, b_qi))
				qual_a, qual_b = MateOverlap._resolve(a_seq[a_qi] == b_seq[b_qi],
													  qual_a, qual_b, a_wins_ties)
				if a_qi in a_quals:
					a_quals[a_qi] = qual_a
				if b_qi in b_quals:
					b_quals[b_qi] = qual_b
		# write the tweaked site qualities back, in variant-base order
		mate_a[3] = [None if i is None else a_quals[i] for i in a_idx]
		mate_b[3] = [None if i is None else b_quals[i] for i in b_idx]


def _full_qual(aln, i):
	"""original base quality at query index i (255 if none stored)"""
	quals = aln.query_qualities
	return 255 if quals is None else quals[i]


# fraction of a UMI's (or atac fragment's) ref and alt reads that must agree
# to call it, when its reads disagree
UMI_CONSENSUS = 0.75

# reads skipped in every mode: secondary (another, lower-scoring placement of a
# read, i.e. a multi-mapper) and QC fail
SKIP_FLAGS = 0x100 | 0x200
# reads skipped in atac mode: also duplicates
ATAC_SKIP_FLAGS = SKIP_FLAGS | 0x400


def read_once(calls):
	"""
	Keep one call per read at a site. A read split into several alignments
	(primary plus supplementary) could otherwise be counted more than once.
	The primary alignment's call wins; a supplementary one is used only when
	the primary doesn't cover the variant site. Secondary alignments never get
	here: they are filtered out earlier, in count_barcodes
	:param calls: iterable of (alignment, allele)
	:return: list of (alignment, allele), in the order first seen
	"""
	best = {}
	for aln, allele in calls:
		# read name and which mate it is
		key = (aln.query_name, aln.flag & 0xC0)
		rank = 1 if aln.is_supplementary else 0
		if key not in best or rank < best[key][0]:
			best[key] = (rank, aln, allele)
	return [(aln, allele) for _, aln, allele in best.values()]


def tag_value(aln, tag):
	"""
	:param aln: pysam.AlignedSegment
	:param tag: name of a cell barcode or UMI tag
	:return: its value as a string, since some pipelines number their cells
	 (BD Rhapsody), or None if the read doesn't have one. STARsolo writes '-'
	 for a barcode or UMI it couldn't assign
	"""
	try:
		value = str(aln.get_tag(tag))
	except KeyError:
		return None
	return None if value in ('', '-') else value


def tag_name(name):
	"""argparse type: check that name can be a BAM tag"""
	if not re.fullmatch('[A-Za-z][A-Za-z0-9]', name):
		raise argparse.ArgumentTypeError(
			"{!r} isn't a BAM tag (two characters, such as CB)".format(name))
	return name


def has_umis(bam, variants, bar, sample=1000, cell_tag='CB', umi_tag='UB'):
	"""
	look at reads around the variants for UMI tags
	:param bam: open pysam.AlignmentFile
	:param variants: list of GenomicPosition
	:param bar: good barcodes dict
	:param sample: stop after this many reads with a good cell barcode
	:param cell_tag, umi_tag: BAM tags holding the cell barcode and the UMI
	:return: True if any of them has a UMI, False if none do, None if
	 no reads with a good cell barcode were found
	"""
	seen = 0
	for x in variants:
		for aln in bam.fetch(x.chrm, max(0, x.pos - 1), x.pos + 1):
			if tag_value(aln, cell_tag) not in bar:
				continue
			if tag_value(aln, umi_tag) is not None:
				return True
			seen += 1
			if seen >= sample:
				return False
	return False if seen else None


def check_ref_allele(x, fasta):
	"""
	warn if a variant's ref allele doesn't match the reference
	:param x: GenomicPosition
	:param fasta: pysam.FastaFile
	"""
	if x.ref == '-':
		return
	found = fasta.fetch(x.chrm, x.start - 1, x.start - 1 + len(x.ref)).upper()
	if found != x.ref.upper():
		warn("ref allele doesn't match the reference ({}), counting anyway: "
			 "{}\t{}\t{}\t{}".format(found or 'past the end', x.chrm, x.start, x.ref, x.alt))


def is_long_read(bam, variants, sample=1000):
	"""
	look at reads around the variants for one longer than short-read
	sequencers make
	:param bam: open pysam.AlignmentFile
	:param variants: list of GenomicPosition
	:param sample: stop after this many reads
	:return: True if the BAM looks like long reads (ONT or PacBio)
	"""
	seen = 0
	for x in variants:
		for aln in bam.fetch(x.chrm, max(0, x.pos - 1), x.pos + 1):
			if aln.query_length > SHORT_READ_MAX:
				return True
			seen += 1
			if seen >= sample:
				return False
	return False


def check_homopolymer(x, fasta):
	"""
	warn if a variant adds or removes bases of a homopolymer long enough that
	long reads often get its length wrong. Only for long-read BAMs
	:param x: GenomicPosition
	:param fasta: pysam.FastaFile
	"""
	if x.kind not in ('ins', 'del'):
		return
	ref = RefWindow(fasta, x.chrm, x.pos - 1, x.pos + len(x.var_ref))
	(_, seq, _), lo, hi = x.repeat_bounds(ref)
	run = hi - lo - 1
	if len(set(seq.upper())) == 1 and run >= HOMOPOLYMER_WARN:
		warn("long reads, and this indel is in a run of {}{} {}s. Sequencing errors "
			 "there look like the variant, so its alt counts may be wrong: "
			 "{}\t{}\t{}\t{}".format('at least ' if ref.cut_short(lo, hi) else '',
								   run, seq[0].upper(), x.chrm, x.start, x.ref, x.alt))


def warn(msg):
	logger.warning(msg)
	print('WARNING: ' + msg, file=sys.stderr)


def die(msg):
	logger.error(msg)
	print('ERROR: ' + msg, file=sys.stderr)
	sys.exit(1)


def chrom_alias(name):
	""":return: the name under the other naming convention: 'chr1' <-> '1', 'chrM' <-> 'MT'"""
	if name == 'chrM':
		return 'MT'
	if name == 'MT':
		return 'chrM'
	return name[3:] if name.startswith('chr') else 'chr' + name


def missing_chroms(variants, references, path):
	"""
	:param variants: list of GenomicPosition
	:param references: chromosome names in a BAM/CRAM header or FASTA index
	:param path: the BAM/CRAM or FASTA, for the message
	:return: a message naming the variants' chromosomes that aren't in
	 references, with a hint if they're there under the other naming convention
	 (chr1 vs 1), or None if they're all there
	"""
	references = set(references)
	missing = sorted({x.chrm for x in variants} - references)
	if not missing:
		return None
	msg = "{}: no chromosome(s) {}".format(path, ', '.join(missing))
	renamed = ['{} vs {}'.format(c, chrom_alias(c)) for c in missing
			   if chrom_alias(c) in references]
	if renamed:
		msg += (". Are the naming conventions different between the variants "
				"and {} ({})?".format(os.path.basename(path), ', '.join(renamed)))
	return msg


def is_cram(path):
	""":return: True if path is a CRAM file"""
	with open(path, 'rb') as f:
		return f.read(4) == b'CRAM'


def is_gzipped(path):
	with open(path, 'rb') as f:
		return f.read(2) == b'\x1f\x8b'


def open_text(path):
	"""open a plain or gzipped (autodetected) text file for reading"""
	return gzip.open(path, 'rt') if is_gzipped(path) else open(path, 'r')


def is_vcf(path):
	"""
	:param path: variant file
	:return: True for VCF (plain, gzip or bgzip) or BCF, autodetected
	"""
	with (gzip.open(path, 'rb') if is_gzipped(path) else open(path, 'rb')) as f:
		head = f.read(16)
	return head.startswith(b'##fileformat=VCF') or head.startswith(b'BCF')


def is_tsv_header(line):
	"""
	:param line: first line of a tsv variant file
	:return: True if it's a header: it starts with '#', or its start column isn't an integer
	"""
	fields = line.rstrip('\r\n').split('\t')
	if line.startswith('#'):
		return True
	if len(fields) < 2:  # blank or not tab-separated: let the parser report it
		return False
	try:
		int(fields[1])
	except ValueError:
		return True
	return False


def read_variants(path, pass_only=False):
	"""
	:param path: tsv variant file (header line optional), or VCF/BCF
	:param pass_only: VCF only, skip records whose FILTER isn't PASS or '.'
	:return: generator of GenomicPosition, one per ALT allele for VCF records
	gene is taken from the VCF ID column and type is the variant kind
	"""
	if not is_vcf(path):
		with open(path, 'r') as regions:
			first = next(regions, None)
			if first is None:
				die("{}: variant file is empty".format(path))
			start = 2
			if not is_tsv_header(first):
				regions, start = itertools.chain([first], regions), 1
			for line_num, lines in enumerate(regions, start=start):
				try:
					x = GenomicPosition(lines)
					x.check_tsv()
				except ValueError as e:
					die("{}: line {}: {}: {!r}".format(path, line_num, e, lines.rstrip('\r\n')))
				yield x
		return
	verbosity = pysam.set_verbosity(0)  # no htslib error about a missing index
	try:
		vcf = pysam.VariantFile(path)
	finally:
		pysam.set_verbosity(verbosity)
	with vcf:
		for rec in vcf:
			if pass_only and list(rec.filter.keys()) not in ([], ['PASS']):
				logger.info("skipping filtered variant: {}\t{}\t{}\t{}".format(
					rec.chrom, rec.pos, rec.ref, ','.join(rec.alts or ())))
				continue
			for alt in rec.alts or ():
				if not alt or set(alt.upper()) - set('ACGTN'):
					warn("skipping symbolic/breakend allele: {}\t{}\t{}\t{}".format(
						rec.chrom, rec.pos, rec.ref, alt))
					continue
				x = GenomicPosition.from_fields(rec.chrom, rec.pos, rec.stop, rec.ref, alt,
												rec.id or '.', '.')
				x.event = x.kind
				yield x


class MatrixOutput:
	"""
	Ref and alt UMI counts per variant and cell, written as two 10x-style
	folders that Seurat's Read10X() and scanpy's read_10x_mtx() can load.
	Rows are variants in the order added, columns are all the given barcodes
	"""
	FILES = ('matrix.mtx.gz', 'barcodes.tsv.gz', 'features.tsv.gz')

	def __init__(self, folder, barcodes):
		"""
		:param folder: output folder. Files left there by an earlier run are
		 removed, so a run that fails can't leave an old matrix next to new tables
		:param barcodes: good barcodes, in the order of the matrix columns
		"""
		self.folder = folder
		self.barcodes = list(barcodes)
		self.column = {b: i for i, b in enumerate(self.barcodes, 1)}
		self.variants = []
		# rows, columns and counts. The number of entries comes first in the
		# file, so they're held (compactly) until the end
		self.entries = {allele: (array('i'), array('i'), array('i')) for allele in ('alt', 'ref')}
		old = [os.path.join(folder, allele, f) for allele in self.entries for f in self.FILES]
		for path in old + [os.path.join(folder, 'variants.tsv')]:
			if os.path.exists(path):
				os.remove(path)

	def add(self, variant, cells):
		"""
		:param variant: GenomicPosition
		:param cells: dict of barcode -> {'ref': UMIs, 'alt': UMIs}
		"""
		self.variants.append(variant)
		for cb in sorted(cells, key=self.column.__getitem__):
			for allele, (rows, cols, counts) in self.entries.items():
				if cells[cb][allele]:
					rows.append(len(self.variants))
					cols.append(self.column[cb])
					counts.append(cells[cb][allele])

	def write(self):
		ids = unique_names('{}:{}:{}>{}'.format(x.chrm, x.start, x.ref, x.alt)
						   for x in self.variants)
		# Seurat replaces these characters in feature names; doing it here
		# keeps the names the same everywhere
		names = unique_names(re.sub('[_|]', '-', i) for i in ids)
		for allele, (rows, cols, counts) in self.entries.items():
			path = os.path.join(self.folder, allele)
			os.makedirs(path, exist_ok=True)
			write_gzip(os.path.join(path, 'barcodes.tsv.gz'), (b + '\n' for b in self.barcodes))
			write_gzip(os.path.join(path, 'features.tsv.gz'),
					   ('{}\t{}\tCustom\n'.format(i, n) for i, n in zip(ids, names)))
			header = ('%%MatrixMarket matrix coordinate integer general\n',
					  '{} {} {}\n'.format(len(names), len(self.barcodes), len(rows)))
			write_gzip(os.path.join(path, 'matrix.mtx.gz'), itertools.chain(
				header, ('{} {} {}\n'.format(*e) for e in zip(rows, cols, counts))))
		with open(os.path.join(self.folder, 'variants.tsv'), 'w') as f:
			f.write('name\tchrm\tstart\tend\tref\talt\ttype\tgene\n')
			for name, x in zip(names, self.variants):
				f.write('{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n'.format(
					name, x.chrm, x.start, x.end, x.ref, x.alt, x.event, x.gene))


def unique_names(names):
	"""
	:return: list of names, with .1, .2, ... added to repeats, skipping any
	 that would match another name
	"""
	names = list(names)
	taken, seen, out = set(names), set(), []
	for name in names:
		new, i = name, 0
		while new in seen or (i and new in taken):
			i += 1
			new = '{}.{}'.format(name, i)
		seen.add(new)
		out.append(new)
	return out


def write_gzip(path, lines):
	"""write text lines gzipped, with no timestamp so the same input gives the same file"""
	with open(path, 'wb') as raw, gzip.GzipFile('', 'wb', fileobj=raw, mtime=0) as gz, \
			io.TextIOWrapper(gz, newline='\n') as f:
		f.writelines(lines)


def check_matrix_barcodes(path, barcodes):
	"""
	:param path: barcodes file
	:param barcodes: dict of the barcodes read from it
	"""
	for b in barcodes:
		if ':' in b:  # CB:UMI is split on the first colon
			die("{}: barcode {!r} contains ':', which --write-mtx can't handle".format(path, b))
	with open_text(path) as f:
		repeats = sum(1 for line in f if line.strip()) - len(barcodes)
	if repeats:
		warn("{}: {} repeated barcode(s); each barcode gets one matrix column".format(path, repeats))


if __name__ == '__main__':
	parser = argparse.ArgumentParser(description='Parse CB barcodes from Single cell rna seq data')
	parser.add_argument('bam_file', help='BAM or CRAM file')
	parser.add_argument('variant_file', help='variants: tsv file (header line optional), or VCF/BCF (optionally gzipped)')
	parser.add_argument('barcodes', help='list of good barcodes file (may be gzipped)')
	parser.add_argument('upn', help='upn/sample name: will be used as prefix for out_file')
	parser.add_argument('-mq', "--mapq", type=int, default=0,
						help='Skip read with mapq smaller than default : 0')
	parser.add_argument('-bq', "--baseq", type=int, default=1,
						help='minimum base quality. SNVs and multi-base substitutions: '
							 'skip reads with a variant base below it. Indels and complex '
							 'variants: ignore bases below it when calling the read. Default: 1')
	parser.add_argument('-r', '--reference', required=True,
						help='reference FASTA the reads were aligned to (indexed, may be '
							 'bgzipped). Used to check variant ref alleles, to find indels '
							 'wherever the aligner put them in a repeat, to realign '
							 'soft-clipped reads at indels, and to decode CRAM input')
	parser.add_argument("--pass-only", action='store_true',
						help='VCF input: skip records whose FILTER is not PASS or .')
	parser.add_argument("--cell-tag", type=tag_name, default='CB', metavar='TAG',
						help='BAM tag holding the cell barcode. Default: CB')
	parser.add_argument("--umi-tag", type=tag_name, default='UB', metavar='TAG',
						help='BAM tag holding the UMI. Default: UB. The README lists the '
							 'tags that common single-cell technologies use')
	parser.add_argument("--atac", action='store_true',
						help='scATAC BAM (no UMI tags): count each fragment (read pair) '
							 'once in place of a UMI, and skip duplicate, secondary '
							 'and QC-fail reads')
	parser.add_argument("--write-mtx", action='store_true',
						help='also write the ref and alt counts per cell as 10x-style '
							 'matrix folders, for Seurat and scanpy, in <upn>_matrix/')

	args = parser.parse_args()

	bam_file = args.bam_file
	variants = args.variant_file
	barcodes_good = args.barcodes
	outfile = args.upn
	bq = args.baseq
	mq = args.mapq
	logger.basicConfig(filename=outfile + '.log', filemode='w+',
					   level=logger.DEBUG,
					   format='%(asctime)s %(levelname)s %(message)s')
	logger.info("Start process")
	cram = is_cram(bam_file)
	variant_list = list(read_variants(variants, args.pass_only))
	logger.info("Number of variants:\t{}".format(len(variant_list)))
	fasta = pysam.FastaFile(args.reference)
	missing = missing_chroms(variant_list, fasta.references, args.reference)
	if missing:
		die(missing)
	for x in variant_list:
		check_ref_allele(x, fasta)

	bars = GenomicPosition.good_barcodes(barcodes_good)
	logger.info("Number of good barcodes:\t{}".format(len(bars)))
	if args.write_mtx:
		check_matrix_barcodes(barcodes_good, bars)
	bam = pysam.AlignmentFile(bam_file, 'rc' if cram else 'rb',  # opened once for all variants
							  reference_filename=args.reference if cram else None)
	# checked up front, so a bad chromosome can't stop the run partway through
	missing = missing_chroms(variant_list, bam.references, bam_file)
	if missing:
		die(missing)
	umis = has_umis(bam, variant_list, bars, cell_tag=args.cell_tag, umi_tag=args.umi_tag)
	if umis is None:
		warn("{}: no reads at the variants have a listed barcode in their {} tag. If there "
			 "should be some, check that the barcodes are written the same way in the BAM "
			 "and the barcodes file (including any -1 suffix), and that --cell-tag is right"
			 .format(bam_file, args.cell_tag))
	if umis is False and not args.atac:
		die("{}: none of the reads with a listed cell barcode ({} tag) have a UMI ({} tag). "
			"If the UMI is in another tag, give it with --umi-tag. "
			"scATAC BAMs have no UMIs: rerun with --atac"
			.format(bam_file, args.cell_tag, args.umi_tag))
	if umis and args.atac:
		warn("{}: --atac given, but reads have UMIs ({} tag); is this a scRNA BAM? "
			 "Counting fragments, not UMIs".format(bam_file, args.umi_tag))
	if is_long_read(bam, variant_list):
		for x in variant_list:
			check_homopolymer(x, fasta)
	matrix = MatrixOutput(outfile + '_matrix', bars) if args.write_mtx else None
	with bam, open(outfile + '_AllCounts.tsv', 'w+') as var, \
			open(outfile + '_counts_CB.tsv', 'w+') as CB, \
			open(outfile + '_counts_UB.tsv', 'w+') as UB:
		# write headers
		var_header = ['chr', 'start', 'end', 'ref', 'alt', 'type', 'gene',
					  'UB_DEPTH', 'UB_ALT', 'UB_VAF', 'CB_barcodes', 'CB:UB_barcodes']
		var_h = '\t'.join(var_header) + '\n'
		var.write(var_h)

		CB_header = ['chrm', 'start', 'end', 'ref', 'alt',
					 'type', 'gene', 'barcode', 'ref_count', 'alt_count', 'total_CB']
		CB_h = '\t'.join(CB_header) + '\n'
		CB.write(CB_h)

		UB_header = ['chrm', 'start', 'end', 'ref', 'alt', 'type',
					 'gene', 'barcode', 'ref_count', 'alt_count', 'total_UB']
		UB_h = '\t'.join(UB_header) + '\n'
		UB.write(UB_h)

		for x in variant_list:
			print(x.chrm, x.start, x.event, x.gene, x.classify())
			if x.kind == 'none':
				warn("skipping variant with the same ref and alt: "
					 "{}\t{}\t{}\t{}".format(x.chrm, x.start, x.ref, x.alt))
				continue
			barcode_counts = x.count_barcodes(bam, bars, mq, bq, fasta, args.atac,
											  args.cell_tag, args.umi_tag)
			# print(check_classify[0])
			counters = x.consensus_calling(barcode_counts[0], barcode_counts[1], var, UB, CB, matrix)

	if matrix is not None:
		matrix.write()

logger.info("end process")

