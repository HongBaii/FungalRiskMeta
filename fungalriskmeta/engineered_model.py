"""Boolean metadata for author-reviewed cross-species model reconstructions."""


def normalize_engineered_model(value):
    """Parse a reviewed flag without inferring biological origin from other fields."""
    if value is None or value == '':
        return False
    if isinstance(value, bool):
        return value
    label = str(value).strip().lower()
    if label == 'true':
        return True
    if label == 'false':
        return False
    raise ValueError(f'Invalid engineered_model: {value!r}; use true or false')
