/*
 * DNA Sequence Analyzer (simple version)
 * --------------------------------------
 * Only uses: stdio.h, arrays, loops, if/else, functions.
 * No pointers, no malloc, no struct, no string.h, no ctype.h.
 * The only file operation is writing the final report (fopen/fprintf/fclose).
 *
 * Menu:
 *   1. Enter a sequence      5. Translation (protein)
 *   2. Statistics            6. Search a motif
 *   3. Reverse complement    7. Save a report
 *   4. Transcription (RNA)   8. Compare two individuals
 *   0. Exit
 *
 * Compile: gcc -Wall -o dna dna_analyzer_simple.c
 */

#include <stdio.h>

#define MAX 1000        /* maximum number of bases */

/* ----- Genetic code -----
 * Bases are ordered T, C, A, G.
 * Codon number = 16 * first + 4 * second + third   (T=0, C=1, A=2, G=3)
 * In the amino acid table, '*' means STOP.                            */
char bases[5]   = "TCAG";
char amino[65]  = "FFLLSSSSYY**CC*W"
                  "LLLLPPPPHHQQRRRR"
                  "IIIMTTTTNNKKSSRR"
                  "VVVVAAAADDEEGGGG";

/* ===================== Small tools ===================== */

/* Number of characters of a text (the text ends with '\0') */
int length_of(char s[])
{
    int i = 0;
    while (s[i] != '\0')
        i++;
    return i;
}

/* Change small letters into capital letters (a -> A) */
void to_upper(char s[], int n)
{
    int i;
    for (i = 0; i < n; i++) {
        if (s[i] >= 'a' && s[i] <= 'z')
            s[i] = s[i] - 32;       /* difference between 'a' and 'A' */
    }
}

/* ===================== Validation ===================== */

/* Returns the position of the first wrong letter, or -1 if all letters are OK */
int check_sequence(char s[], int n)
{
    int i;
    for (i = 0; i < n; i++) {
        if (s[i] != 'A' && s[i] != 'C' && s[i] != 'G' && s[i] != 'T')
            return i;
    }
    return -1;
}

/* ===================== Statistics ===================== */

/* How many times does 'letter' appear in the sequence? */
int count_base(char s[], int n, char letter)
{
    int i, count = 0;
    for (i = 0; i < n; i++) {
        if (s[i] == letter)
            count++;
    }
    return count;
}

/* GC content in percent */
float gc_content(char s[], int n)
{
    int gc = count_base(s, n, 'G') + count_base(s, n, 'C');
    return 100.0 * gc / n;
}

/* ===================== Reverse complement ===================== */

char complement(char b)
{
    if (b == 'A') return 'T';
    if (b == 'T') return 'A';
    if (b == 'C') return 'G';
    return 'C';                         /* b is 'G' */
}

/* result = the opposite strand, read from the end to the start */
void reverse_complement(char s[], int n, char result[])
{
    int i;
    for (i = 0; i < n; i++)
        result[i] = complement(s[n - 1 - i]);
    result[n] = '\0';
}

/* ===================== Transcription ===================== */

/* DNA -> RNA : T becomes U */
void transcribe(char s[], int n, char rna[])
{
    int i;
    for (i = 0; i < n; i++) {
        if (s[i] == 'T')
            rna[i] = 'U';
        else
            rna[i] = s[i];
    }
    rna[n] = '\0';
}

/* ===================== Translation ===================== */

/* Position of a base in "TCAG": T=0, C=1, A=2, G=3 */
int base_number(char b)
{
    int i;
    for (i = 0; i < 4; i++) {
        if (bases[i] == b)
            return i;
    }
    return -1;
}

/* The amino acid coded by 3 bases */
char get_amino_acid(char a, char b, char c)
{
    int number = 16 * base_number(a) + 4 * base_number(b) + base_number(c);
    return amino[number];
}

/* Finds the first ATG, then reads 3 bases at a time until a STOP codon.
 * Returns the position of ATG, or -1 if there is no ATG.                 */
int translate(char s[], int n, char protein[])
{
    int start = -1;
    int i, count = 0;
    char letter;

    for (i = 0; i + 2 < n && start == -1; i++) {
        if (s[i] == 'A' && s[i + 1] == 'T' && s[i + 2] == 'G')
            start = i;
    }
    if (start == -1) {
        protein[0] = '\0';
        return -1;
    }

    for (i = start; i + 2 < n; i = i + 3) {
        letter = get_amino_acid(s[i], s[i + 1], s[i + 2]);
        if (letter == '*')
            break;                      /* STOP codon: end of the protein */
        protein[count] = letter;
        count++;
    }
    protein[count] = '\0';
    return start;
}

/* ===================== Motif search ===================== */

/* Prints every position where the motif is found. Returns how many. */
int find_motif(char s[], int n, char motif[], int m)
{
    int i, j, found = 0;

    for (i = 0; i + m <= n; i++) {
        j = 0;
        while (j < m && s[i + j] == motif[j])   /* stops at the first difference */
            j++;
        if (j == m) {
            printf("  Found at position %d\n", i + 1);
            found++;
        }
    }
    return found;
}

/* ===================== Individual comparison ===================== */

/* Compares two sequences and reports their percentage similarity.
 * A mutation is detected when at least one base differs, the lengths
 * differ, or similarity falls below the supplied threshold. */
float compare_individuals(char first[], int first_n,
                          char second[], int second_n,
                          float mutation_threshold)
{
    int i;
    int matches = 0;
    int mutations = 0;
    int length_difference;
    int longest;
    float similarity;

    int compare_length = first_n < second_n ? first_n : second_n;
    longest = first_n > second_n ? first_n : second_n;

    for (i = 0; i < compare_length; i++) {
        if (first[i] == second[i])
            matches++;
        else
            mutations++;
    }

    length_difference = first_n - second_n;
    if (length_difference < 0)
        length_difference = -length_difference;

    if (longest == 0)
        similarity = 100.0;
    else
        similarity = 100.0 * matches / longest;

    printf("Similarity: %.2f %%\n", similarity);
    printf("Substitution differences: %d\n", mutations);
    printf("Length difference: %d base(s)\n", length_difference);

    if (mutations > 0)
        printf("Mismatched positions (1-based): ");

    for (i = 0, mutations = 0; i < compare_length; i++) {
        if (first[i] != second[i]) {
            if (mutations > 0)
                printf(", ");
            printf("%d", i + 1);
            mutations++;
        }
    }
    if (mutations > 0)
        printf("\n");

    if (similarity < mutation_threshold)
        printf("Mutation detected: similarity is below %.2f %%.\n",
               mutation_threshold);
    else if (length_difference > 0)
        printf("Mutation detected: the sequences have different lengths.\n");
    else if (mutations > 0)
        printf("Mutation detected: substitutions were found.\n");
    else
        printf("No mutation detected: both sequences are identical.\n");

    return similarity;
}

/* ===================== Report ===================== */

void save_report(char s[], int n, char filename[])
{
    FILE *f;
    char rc[MAX + 1], rna[MAX + 1], protein[MAX + 1];
    int start;

    f = fopen(filename, "w");
    if (f == NULL) {
        printf("Cannot create the file.\n");
        return;
    }

    reverse_complement(s, n, rc);
    transcribe(s, n, rna);
    start = translate(s, n, protein);

    fprintf(f, "===== DNA ANALYSIS REPORT =====\n\n");
    fprintf(f, "Length         : %d bases\n", n);
    fprintf(f, "Number of A    : %d\n", count_base(s, n, 'A'));
    fprintf(f, "Number of C    : %d\n", count_base(s, n, 'C'));
    fprintf(f, "Number of G    : %d\n", count_base(s, n, 'G'));
    fprintf(f, "Number of T    : %d\n", count_base(s, n, 'T'));
    fprintf(f, "GC content     : %.2f %%\n\n", gc_content(s, n));
    fprintf(f, "DNA            : %s\n", s);
    fprintf(f, "Reverse compl. : %s\n", rc);
    fprintf(f, "RNA            : %s\n", rna);
    if (start == -1)
        fprintf(f, "Protein        : no start codon (ATG) found\n");
    else
        fprintf(f, "Protein        : %s (start at position %d)\n",
                protein, start + 1);

    fclose(f);
    printf("Report saved in %s\n", filename);
}

/* ===================== Main program ===================== */

int main(void)
{
    char seq[MAX + 1];          /* the DNA sequence */
    char second_seq[MAX + 1];   /* sequence for individual comparison */
    char result[MAX + 1];       /* used for reverse complement and RNA */
    char protein[MAX + 1];
    char text[100];             /* motif or file name typed by the user */
    int n = 0;                  /* length of the sequence, 0 = nothing loaded */
    int choice = -1;
    int bad, start, found, m, second_n;
    float mutation_threshold;

    while (choice != 0) {
        printf("\n===== DNA Sequence Analyzer =====\n");
        printf("1. Enter a sequence\n");
        printf("2. Statistics (counts, GC content)\n");
        printf("3. Reverse complement\n");
        printf("4. Transcription (DNA -> RNA)\n");
        printf("5. Translation (protein)\n");
        printf("6. Search a motif\n");
        printf("7. Save a report\n");
        printf("8. Compare two individuals\n");
        printf("0. Exit\n");
        printf("Your choice: ");
        scanf("%d", &choice);

        if (choice == 1) {
            printf("Enter the sequence (letters A, C, G, T): ");
            scanf("%1000s", seq);
            n = length_of(seq);
            to_upper(seq, n);
            bad = check_sequence(seq, n);
            if (bad != -1) {
                printf("Error: wrong letter '%c' at position %d.\n",
                       seq[bad], bad + 1);
                n = 0;
            } else {
                printf("Sequence OK: %d bases.\n", n);
            }
        }
        else if (choice >= 2 && choice <= 8 && n == 0) {
            printf("Enter a sequence first (option 1).\n");
        }
        else if (choice == 2) {
            printf("Length: %d bases\n", n);
            printf("A = %d\n", count_base(seq, n, 'A'));
            printf("C = %d\n", count_base(seq, n, 'C'));
            printf("G = %d\n", count_base(seq, n, 'G'));
            printf("T = %d\n", count_base(seq, n, 'T'));
            printf("GC content: %.2f %%\n", gc_content(seq, n));
        }
        else if (choice == 3) {
            reverse_complement(seq, n, result);
            printf("Reverse complement:\n%s\n", result);
        }
        else if (choice == 4) {
            transcribe(seq, n, result);
            printf("RNA:\n%s\n", result);
        }
        else if (choice == 5) {
            start = translate(seq, n, protein);
            if (start == -1)
                printf("No start codon (ATG) found.\n");
            else
                printf("Start at position %d\nProtein: %s\n", start + 1, protein);
        }
        else if (choice == 6) {
            printf("Motif to search: ");
            scanf("%99s", text);
            m = length_of(text);
            to_upper(text, m);
            found = find_motif(seq, n, text, m);
            printf("%d occurrence(s).\n", found);
        }
        else if (choice == 7) {
            printf("Report file name (example: report.txt): ");
            scanf("%99s", text);
            save_report(seq, n, text);
        }
        else if (choice == 8) {
            printf("Enter the second individual sequence (A, C, G, T): ");
            scanf("%1000s", second_seq);
            second_n = length_of(second_seq);
            to_upper(second_seq, second_n);
            bad = check_sequence(second_seq, second_n);

            if (bad != -1) {
                printf("Error: wrong letter '%c' at position %d.\n",
                       second_seq[bad], bad + 1);
            } else {
                printf("Minimum similarity to classify as no mutation (0-100): ");
                scanf("%f", &mutation_threshold);
                if (mutation_threshold < 0.0 || mutation_threshold > 100.0) {
                    printf("Error: the threshold must be between 0 and 100.\n");
                } else {
                    compare_individuals(seq, n, second_seq, second_n,
                                        mutation_threshold);
                }
            }
        }
        else if (choice != 0) {
            printf("Invalid choice.\n");
        }
    }

    printf("Goodbye!\n");
    return 0;
}
