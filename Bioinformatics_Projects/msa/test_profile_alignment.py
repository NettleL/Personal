from .profile_alignment import main_profile_alignment

profile1 = [
    "ACTGTTT",
    "ACTA-TT",
    "A--GTTT"
]

profile2 = [
    "ATGAG",
    "AT-TG",
    "ATGTG"
]

aligned_profile, score = main_profile_alignment(profile1, profile2, True)

# python -m msa.test_profile_alignment