from espript_prepare_input import parse_positions, split_coord_tokens


def test_parse_positions_skips_empty_tokens() -> None:
    assert parse_positions(" 5, 7 , , 9 ") == ["5", "7", "9"]


def test_split_coord_tokens_normalizes_ranges_and_points() -> None:
    assert split_coord_tokens("R12-F15; K18 ; 30..28") == ["12-15", "18", "28-30"]
